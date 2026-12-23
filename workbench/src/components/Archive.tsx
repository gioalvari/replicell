import type { Status } from "../types";

const STUDIES = [
  { id: "t2d", name: "T2D" },
  { id: "ipf", name: "IPF" },
  { id: "ad", name: "AD" },
  { id: "crc", name: "CRC" },
] as const;

export function Archive({ status }: { status: Status | null }) {
  const ready = status?.archive_ready === true;
  return (
    <section className="panel" aria-labelledby="h-archive" data-testid="archive">
      <h2 id="h-archive">Study archive</h2>
      <p className="lede">Four completed checks, kept as read-only reports. They are reference examples, not runs made in this workbench.</p>
      {status === null ? (
        <p className="state" role="status">Checking whether the archive is available…</p>
      ) : !ready ? (
        <p className="notice" data-testid="archive-unavailable">
          The archived reports are not available on this machine. Start the workbench with the archive folder configured to open them. No results are shown in their place.
        </p>
      ) : (
        <>
          <ul className="archive">
            {STUDIES.map((s) => (
              <li key={s.id}>
                <a
                  className="archive__link"
                  href={`/archive/Replicell.html#study/${s.id}`}
                  target="_blank"
                  rel="noopener noreferrer"
                  data-testid={`archive-link-${s.id}`}
                >
                  <span className="archive__name">{s.name}</span>
                  <span className="archive__hint">Open archived report<span className="sr-only"> (opens in a new tab)</span></span>
                </a>
              </li>
            ))}
          </ul>
          <p className="small">
            The T2D check also has a{" "}
            <a href="/archive/T2D.html" target="_blank" rel="noopener noreferrer" data-testid="archive-link-t2d-detail">
              detailed report<span className="sr-only"> (opens in a new tab)</span>
            </a>.
          </p>
        </>
      )}
    </section>
  );
}
