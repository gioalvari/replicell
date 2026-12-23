// Vite config, per https://vite.dev/config/ and @vitejs/plugin-react README.
import react from "@vitejs/plugin-react";
import { defineConfig, type Plugin } from "vite";

// Strict same-origin Content-Security-Policy (frame-ancestors needs an HTTP header, not meta), production build only
// (the dev server injects an inline React Refresh preamble).
const csp: Plugin = {
  name: "replicell-csp",
  apply: "build",
  transformIndexHtml(html) {
    const policy = [
      "default-src 'self'",
      "script-src 'self'",
      "style-src 'self'",
      "img-src 'self' data:",
      "connect-src 'self'",
      "font-src 'self'",
      "object-src 'none'",
      "base-uri 'none'",
      "form-action 'none'",
    ].join("; ");
    return html.replace(
      "<!-- csp -->",
      `<meta http-equiv="Content-Security-Policy" content="${policy}">`,
    );
  },
};

export default defineConfig({
  plugins: [react(), csp],
  build: { outDir: "dist", sourcemap: false, assetsInlineLimit: 0 },
  server: {
    host: "127.0.0.1",
    // Dev only: the backend checks exact same-origin Origin on POST, so
    // run real analyses against the built app served by the backend.
    proxy: { "/api": "http://127.0.0.1:8765", "/archive": "http://127.0.0.1:8765" },
  },
});
