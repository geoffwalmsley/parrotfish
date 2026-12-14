// The built page's Content-Security-Policy (a <meta> that vite.config.ts adds to index.html).
// DESIGN.md, "Your data stays here": nothing is loaded from or sent to another site. Every
// directive allows this origin at most; tests/csp.test.ts checks that none names another.

export const CSP_DIRECTIVES: Readonly<Record<string, readonly string[]>> = {
  "default-src": ["'self'"],
  // 'wasm-unsafe-eval' lets the page and the worker compile the WebAssembly module.
  "script-src": ["'self'", "'wasm-unsafe-eval'"],
  // Plotly sets inline styles and adds a <style> element.
  "style-src": ["'self'", "'unsafe-inline'"],
  // PNG and SVG exports are data: and blob: URLs made in the page.
  "img-src": ["'self'", "data:", "blob:"],
  "font-src": ["'self'"],
  // fetch() and the like: this origin only (the .wasm file).
  "connect-src": ["'self'"],
  "worker-src": ["'self'"],
  "object-src": ["'none'"],
  "base-uri": ["'none'"],
  "form-action": ["'none'"],
};

export const CONTENT_SECURITY_POLICY = Object.entries(CSP_DIRECTIVES)
  .map(([directive, sources]) => `${directive} ${sources.join(" ")}`)
  .join("; ");
