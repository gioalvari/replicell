"""Read-only catalog of trusted local H5AD files in one allowed folder.

Only direct children ``*.h5ad`` of an explicitly configured local directory
are exposed. Clients only ever see opaque server-generated IDs; paths are
never accepted from or returned to clients. Symlinks are never followed and
HDF5 structures are checked before any file is handed to a caller.
"""

from __future__ import annotations

import contextlib
import os
import secrets
import stat
import threading
from collections.abc import Iterator
from pathlib import Path
from typing import Any, BinaryIO

import h5py
import numpy as np

MAX_FILES = 100
MAX_FILE_BYTES = 64 * 1024**3
MAX_OBJECTS = 20_000
MAX_DEPTH = 16
MAX_ATTRS = 256
MAX_KEYS = 10_000
MAX_NAME_LEN = 256
# deflate, shuffle, fletcher32, scaleoffset, lzf
ALLOWED_FILTERS = frozenset({1, 2, 3, 6, 32000})
_GENERIC_ERROR = "invalid or unavailable file"

_Identity = tuple[str, int, int, int, int]  # name, dev, ino, mtime_ns, size


def _fail() -> ValueError:
    return ValueError(_GENERIC_ERROR)


class Catalog:
    """Catalog of direct-child ``*.h5ad`` files in one allowed folder.

    Parameters
    ----------
    root : Path or None
        Explicitly allowed local directory. ``None`` disables the catalog.
    """

    def __init__(self, root: Path | None) -> None:
        """Pin the root directory identity; ``None`` disables the catalog."""
        self._lock = threading.Lock()
        self._by_id: dict[str, _Identity] = {}
        self._by_identity: dict[_Identity, str] = {}
        self._root: str | None = None
        self._root_key: tuple[int, int] | None = None
        if root is None:
            return
        path = os.path.abspath(os.fspath(root))
        try:
            st = os.lstat(path)
        except OSError:
            raise _fail() from None
        if not stat.S_ISDIR(st.st_mode):
            raise ValueError("catalog root must be a local directory")
        self._root = path
        self._root_key = (st.st_dev, st.st_ino)

    @property
    def enabled(self) -> bool:
        """Whether a root folder is configured."""
        return self._root is not None

    @contextlib.contextmanager
    def _dir_fd(self) -> Iterator[int]:
        if self._root is None or self._root_key is None:
            raise _fail()
        flags = os.O_RDONLY | getattr(os, "O_DIRECTORY", 0) | os.O_NOFOLLOW
        try:
            fd = os.open(self._root, flags)
        except OSError:
            raise _fail() from None
        try:
            st = os.fstat(fd)
            if (st.st_dev, st.st_ino) != self._root_key:
                raise _fail()
            yield fd
        finally:
            os.close(fd)

    def list_files(self) -> list[dict[str, Any]]:
        """List direct-child H5AD files as ``{id, name, size}`` dicts."""
        if not self.enabled:
            return []
        found: list[_Identity] = []
        with self._dir_fd() as dfd:
            try:
                names = sorted(os.listdir(dfd))
            except OSError:
                raise _fail() from None
            for name in names:
                if not name.endswith(".h5ad") or name.startswith("."):
                    continue
                if len(name) > MAX_NAME_LEN or "/" in name:
                    continue
                try:
                    st = os.stat(name, dir_fd=dfd, follow_symlinks=False)
                except OSError:
                    continue
                if not stat.S_ISREG(st.st_mode) or st.st_size > MAX_FILE_BYTES:
                    continue
                found.append((name, st.st_dev, st.st_ino, st.st_mtime_ns, st.st_size))
                if len(found) >= MAX_FILES:
                    break
        out: list[dict[str, Any]] = []
        with self._lock:
            live = set(found)
            for ident in [i for i in self._by_identity if i not in live]:
                self._by_id.pop(self._by_identity.pop(ident), None)
            for ident in found:
                fid = self._by_identity.get(ident)
                if fid is None:
                    fid = secrets.token_hex(16)
                    self._by_identity[ident] = fid
                    self._by_id[fid] = ident
                out.append({"id": fid, "name": ident[0], "size": ident[4]})
        return out

    def _lookup(self, file_id: object) -> _Identity:
        if (
            not isinstance(file_id, str)
            or len(file_id) != 32
            or any(c not in "0123456789abcdef" for c in file_id)
        ):
            raise _fail()
        with self._lock:
            ident = self._by_id.get(file_id)
        if ident is None:
            raise _fail()
        return ident

    @contextlib.contextmanager
    def open_file(self, file_id: str) -> Iterator[BinaryIO]:
        """Yield a read-only, seekable, HDF5-checked binary stream."""
        if not self.enabled:
            raise _fail()
        ident = self._lookup(file_id)
        name = ident[0]
        with self._dir_fd() as dfd:
            flags = os.O_RDONLY | os.O_NOFOLLOW | getattr(os, "O_NONBLOCK", 0)
            try:
                fd = os.open(name, flags, dir_fd=dfd)
            except OSError:
                raise _fail() from None
        try:
            stream = os.fdopen(fd, "rb")
        except OSError:
            os.close(fd)
            raise _fail() from None
        with stream:
            self._check_fd(stream.fileno(), ident)
            try:
                _check_hdf5(stream)
            except ValueError:
                raise
            except Exception:
                raise _fail() from None
            self._check_fd(stream.fileno(), ident)
            stream.seek(0)
            yield stream
            self._check_fd(stream.fileno(), ident)

    @staticmethod
    def _check_fd(fd: int, ident: _Identity) -> None:
        try:
            st = os.fstat(fd)
        except OSError:
            raise _fail() from None
        if (
            not stat.S_ISREG(st.st_mode)
            or (
                st.st_dev,
                st.st_ino,
                st.st_mtime_ns,
                st.st_size,
            )
            != ident[1:]
        ):
            raise _fail()

    def inspect(self, file_id: str) -> dict[str, Any]:
        """Return structural metadata (shapes and column names only)."""
        with self.open_file(file_id) as stream:
            try:
                with h5py.File(stream, "r") as f:
                    return _inspect(f)
            except ValueError:
                raise _fail() from None
            except Exception:
                raise _fail() from None


def _check_hdf5(stream: BinaryIO) -> None:
    stream.seek(0)
    with h5py.File(stream, "r") as f:
        visited: set[tuple[int, int]] = set()
        count = 0

        def check_attrs(obj: h5py.HLObject) -> None:
            if len(obj.attrs) > MAX_ATTRS:
                raise _fail()

        def walk(group: h5py.Group, depth: int) -> None:
            nonlocal count
            if depth > MAX_DEPTH:
                raise _fail()
            check_attrs(group)
            for key in group:
                count += 1
                if count > MAX_OBJECTS or len(key) > MAX_NAME_LEN:
                    raise _fail()
                link = group.get(key, getlink=True)
                if not isinstance(link, h5py.HardLink):
                    raise _fail()
                obj = group[key]
                info = h5py.h5o.get_info(obj.id)
                addr = (info.fileno, info.addr)
                if addr in visited:
                    continue
                visited.add(addr)
                if isinstance(obj, h5py.Group):
                    walk(obj, depth + 1)
                elif isinstance(obj, h5py.Dataset):
                    check_dataset(obj)
                else:
                    raise _fail()

        def check_dataset(ds: h5py.Dataset) -> None:
            check_attrs(ds)
            if ds.ndim > 2 or ds.dtype.kind not in "biufSOUV":
                raise _fail()
            plist = ds.id.get_create_plist()
            if plist.get_layout() == h5py.h5d.VIRTUAL:
                raise _fail()
            if plist.get_external_count() > 0:
                raise _fail()
            for i in range(plist.get_nfilters()):
                if plist.get_filter(i)[0] not in ALLOWED_FILTERS:
                    raise _fail()

        walk(f, 0)


def _str_list(value: object) -> list[str]:
    if isinstance(value, (str, bytes)):
        value = [value]
    arr = np.asarray(value)
    if arr.ndim != 1 or arr.size > MAX_KEYS:
        raise _fail()
    out = []
    for item in arr.tolist():
        if isinstance(item, bytes):
            item = item.decode("utf-8")
        if not isinstance(item, str) or len(item) > MAX_NAME_LEN:
            raise _fail()
        out.append(item)
    return out


def _frame(f: h5py.Group, key: str) -> tuple[int, list[str]]:
    grp = f.get(key)
    if not isinstance(grp, h5py.Group):
        raise _fail()
    index_name = grp.attrs.get("_index")
    if isinstance(index_name, bytes):
        index_name = index_name.decode("utf-8")
    if not isinstance(index_name, str):
        raise _fail()
    idx = grp.get(index_name)
    if isinstance(idx, h5py.Group):  # categorical / nullable string index
        idx = idx.get("codes") if "codes" in idx else idx.get("values")
    if not isinstance(idx, h5py.Dataset) or idx.ndim != 1:
        raise _fail()
    order = grp.attrs.get("column-order", [])
    keys = [] if np.asarray(order).size == 0 else _str_list(order)
    for k in keys:
        if k not in grp or k == index_name:
            raise _fail()
    return int(idx.shape[0]), keys


def _matrix_shape(node: object) -> tuple[int, int]:
    if isinstance(node, h5py.Dataset):
        if node.ndim != 2 or node.dtype.kind not in "biuf":
            raise _fail()
        return int(node.shape[0]), int(node.shape[1])
    if not isinstance(node, h5py.Group):
        raise _fail()
    enc = node.attrs.get("encoding-type")
    if isinstance(enc, bytes):
        enc = enc.decode("utf-8")
    if enc not in ("csr_matrix", "csc_matrix"):
        raise _fail()
    shape = np.asarray(node.attrs.get("shape"))
    if shape.shape != (2,) or shape.dtype.kind not in "iu" or (shape < 0).any():
        raise _fail()
    n_rows, n_cols = int(shape[0]), int(shape[1])
    data, indices, indptr = (node.get(k) for k in ("data", "indices", "indptr"))
    for ds in (data, indices, indptr):
        if not isinstance(ds, h5py.Dataset) or ds.ndim != 1:
            raise _fail()
    if data.shape != indices.shape or indices.dtype.kind not in "iu":
        raise _fail()
    major = n_rows if enc == "csr_matrix" else n_cols
    if indptr.shape[0] != major + 1 or indptr.dtype.kind not in "iu":
        raise _fail()
    return n_rows, n_cols


def _inspect(f: h5py.File) -> dict[str, Any]:
    n_obs, obs_keys = _frame(f, "obs")
    n_vars, var_keys = _frame(f, "var")
    layers: list[dict[str, Any]] = []
    if "X" in f:
        if _matrix_shape(f["X"]) != (n_obs, n_vars):
            raise _fail()
        layers.append({"name": "X", "n_vars": n_vars, "var_keys": var_keys})
    if "raw" in f:
        raw = f["raw"]
        if not isinstance(raw, h5py.Group):
            raise _fail()
        raw_vars, raw_keys = _frame(raw, "var")
        if _matrix_shape(raw.get("X")) != (n_obs, raw_vars):
            raise _fail()
        layers.append({"name": "raw.X", "n_vars": raw_vars, "var_keys": raw_keys})
    if "layers" in f:
        grp = f["layers"]
        if not isinstance(grp, h5py.Group):
            raise _fail()
        for name in sorted(grp):
            if name in ("X", "raw.X") or len(name) > MAX_NAME_LEN:
                raise _fail()
            if _matrix_shape(grp[name]) != (n_obs, n_vars):
                raise _fail()
            layers.append({"name": name, "n_vars": n_vars, "var_keys": var_keys})
    return {"n_obs": n_obs, "n_vars": n_vars, "obs_keys": obs_keys, "layers": layers}
