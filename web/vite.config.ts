/// <reference types="vitest/config" />
// The web app's build (Vite) and tests (Vitest): TECHNICAL.md, "Web app".

import { fileURLToPath } from "node:url";
import tailwindcss from "@tailwindcss/vite";
import react from "@vitejs/plugin-react";
import { playwright } from "@vitest/browser-playwright";
import { defineConfig, type Plugin } from "vite";
import { docsPages } from "./scripts/docsPlugin.ts";
import { CONTENT_SECURITY_POLICY, hostHeadersFile } from "./src/csp.ts";

const here = (path: string) => fileURLToPath(new URL(path, import.meta.url));

/** The WebAssembly package wasm-pack writes (`npm run wasm`, git-ignored). */
const wasmPkg = here("../crates/parrotfish-wasm/pkg");

/**
 * Puts the Content-Security-Policy in the built page's <head>, first. Only in the build: Vite's
 * dev server injects inline scripts (React's fast refresh), which the policy forbids.
 */
function contentSecurityPolicy(): Plugin {
  return {
    name: "parrotfish-csp",
    apply: "build",
    transformIndexHtml: {
      order: "post",
      handler: () => [
        {
          tag: "meta",
          attrs: { "http-equiv": "Content-Security-Policy", content: CONTENT_SECURITY_POLICY },
          injectTo: "head-prepend",
        },
      ],
    },
    // The same policy as a response header, in Cloudflare Pages' `_headers` (#25).
    generateBundle() {
      this.emitFile({ type: "asset", fileName: "_headers", source: hostHeadersFile() });
    },
  };
}

export default defineConfig({
  // Relative URLs, so the build runs from any path of a static host (#25).
  base: "./",
  plugins: [react(), tailwindcss(), contentSecurityPolicy(), docsPages()],
  resolve: {
    alias: { "parrotfish-wasm": wasmPkg },
  },
  // Plotly's dependencies (has-hover) read Node's `global`.
  define: { global: "globalThis" },
  // wasm-bindgen's glue finds the .wasm file with import.meta.url: module workers only.
  worker: { format: "es" },
  server: {
    fs: {
      allow: [
        here("."),
        wasmPkg,
        here("../reference/output"),
        here("../reference/TROPFISHR_COMMIT"),
      ],
    },
  },
  build: {
    target: "es2022",
    // Plotly's partial bundle is about 1 MB minified; it is its own chunk, loaded with the plot.
    chunkSizeWarningLimit: 1200,
  },
  test: {
    projects: [
      {
        extends: true,
        test: {
          name: "unit",
          include: ["tests/**/*.test.ts"],
          exclude: ["tests/**/*.browser.test.{ts,tsx}"],
          environment: "node",
        },
      },
      {
        extends: true,
        test: {
          name: "browser",
          include: ["tests/**/*.browser.test.{ts,tsx}"],
          browser: {
            enabled: true,
            headless: true,
            // The Chrome installed on the machine (and on GitHub's Ubuntu runners), so the
            // tests download no browser.
            provider: playwright({ launchOptions: { channel: "chrome" } }),
            instances: [{ browser: "chromium" }],
            viewport: { width: 1440, height: 900 },
          },
        },
      },
    ],
  },
});
