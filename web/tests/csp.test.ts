// Nothing is loaded from or sent to another site (DESIGN.md, "Your data stays here"): the
// Content-Security-Policy allows this origin only, and the page names no other.

import { readFileSync } from "node:fs";
import { expect, test } from "vitest";
import {
  CONTENT_SECURITY_POLICY,
  CSP_DIRECTIVES,
  HOST_HEADERS,
  hostHeadersFile,
} from "../src/csp.ts";

const read = (path: string) => readFileSync(new URL(path, import.meta.url), "utf8");

// The sources a directive may name: none is another origin. data: and blob: are URLs the page
// makes itself (the PNG and SVG exports).
const ALLOWED = new Set([
  "'self'",
  "'none'",
  "'wasm-unsafe-eval'",
  "'unsafe-inline'",
  "data:",
  "blob:",
]);

test("connect-src is 'self': no request to another origin", () => {
  expect(CSP_DIRECTIVES["connect-src"]).toEqual(["'self'"]);
  expect(CONTENT_SECURITY_POLICY).toContain("connect-src 'self';");
});

test("every directive allows this origin at most", () => {
  for (const [directive, sources] of Object.entries(CSP_DIRECTIVES)) {
    for (const source of sources) expect(ALLOWED, `${directive} ${source}`).toContain(source);
  }
});

test("the fallback, scripts, workers, objects and forms are restricted", () => {
  expect(CSP_DIRECTIVES["default-src"]).toEqual(["'self'"]);
  expect(CSP_DIRECTIVES["script-src"]).not.toContain("'unsafe-inline'");
  expect(CSP_DIRECTIVES["script-src"]).not.toContain("'unsafe-eval'");
  expect(CSP_DIRECTIVES["worker-src"]).toEqual(["'self'"]);
  expect(CSP_DIRECTIVES["object-src"]).toEqual(["'none'"]);
  expect(CSP_DIRECTIVES["form-action"]).toEqual(["'none'"]);
});

test("index.html and the theme script name no other site", () => {
  for (const file of ["../index.html", "../public/theme-init.js"]) {
    expect(read(file), file).not.toMatch(/(https?:)?\/\/[a-z0-9.-]+\.[a-z]/i);
  }
});

test("the host's headers carry the same policy, and forbid framing", () => {
  expect(HOST_HEADERS["Content-Security-Policy"]).toBe(
    `${CONTENT_SECURITY_POLICY}; frame-ancestors 'none'`,
  );
  const file = hostHeadersFile();
  expect(file.startsWith("/*\n")).toBe(true);
  expect(file).toContain(`  Content-Security-Policy: ${HOST_HEADERS["Content-Security-Policy"]}\n`);
  expect(file).toContain("  X-Content-Type-Options: nosniff\n");
  expect(file).not.toMatch(/(https?:)?\/\/[a-z0-9.-]+\.[a-z]/i);
});
