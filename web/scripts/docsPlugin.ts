// Vite plugin that renders web/src/docs/ into static HTML pages under dist/docs/,
// plus dist/sitemap.xml and dist/robots.txt, and serves the same pages during `vite dev`.

import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import type { Plugin } from "vite";
import type { ShotAsset, ShotName } from "../src/docs/types.ts";

const webRoot = fileURLToPath(new URL("..", import.meta.url));
const repoRoot = fileURLToPath(new URL("../..", import.meta.url));

const SHOT_NAMES: readonly ShotName[] = [
  "check",
  "restructure",
  "workspace",
  "fit",
  "report",
  "surface",
];

function readMeta(): { version: string; tropfishrCommit: string; tropfishrCommitFull: string } {
  const tropfishrCommitFull = readFileSync(`${repoRoot}/reference/TROPFISHR_COMMIT`, "utf8").trim();
  const cargo = readFileSync(`${repoRoot}/Cargo.toml`, "utf8");
  const versionMatch = /^version\s*=\s*"([^"]+)"/m.exec(cargo);
  const version = versionMatch?.[1] ?? "unknown";
  return {
    version,
    tropfishrCommit: tropfishrCommitFull.slice(0, 7),
    tropfishrCommitFull,
  };
}

function readShotSizes(): Record<ShotName, { width: number; height: number }> {
  return JSON.parse(readFileSync(`${webRoot}/src/assets/landing/shots.json`, "utf8")) as Record<
    ShotName,
    { width: number; height: number }
  >;
}

function devShots(): Record<ShotName, ShotAsset> {
  const sizes = readShotSizes();
  const out = {} as Record<ShotName, ShotAsset>;
  for (const name of SHOT_NAMES) {
    out[name] = {
      light: `/src/assets/landing/${name}-light.webp`,
      dark: `/src/assets/landing/${name}-dark.webp`,
      width: sizes[name].width,
      height: sizes[name].height,
    };
  }
  return out;
}

function buildShots(
  bundle: Record<string, { type: string; fileName: string }>,
  rootHref: string,
): Record<ShotName, ShotAsset> {
  const sizes = readShotSizes();
  const files = Object.values(bundle)
    .filter((entry) => entry.type === "asset")
    .map((entry) => entry.fileName);
  const findShot = (name: ShotName, theme: "light" | "dark"): string => {
    const match = files.find((file) =>
      new RegExp(`^assets/${name}-${theme}-[^/]+\\.webp$`).test(file),
    );
    if (!match) {
      throw new Error(`docsPlugin: could not find built screenshot asset for ${name}-${theme}`);
    }
    return `${rootHref}${match}`;
  };
  const out = {} as Record<ShotName, ShotAsset>;
  for (const name of SHOT_NAMES) {
    out[name] = {
      light: findShot(name, "light"),
      dark: findShot(name, "dark"),
      width: sizes[name].width,
      height: sizes[name].height,
    };
  }
  return out;
}

export function docsPages(): Plugin {
  return {
    name: "parrotfish-docs",
    configureServer(server) {
      server.middlewares.use(async (req, res, next) => {
        const rawUrl = req.url ?? "";
        const urlPath = rawUrl.split("?")[0] ?? "";
        if (
          urlPath !== "/sitemap.xml" &&
          urlPath !== "/robots.txt" &&
          urlPath !== "/docs" &&
          !urlPath.startsWith("/docs/")
        ) {
          next();
          return;
        }
        try {
          const mod = (await server.ssrLoadModule(
            "/src/docs/renderDocument.tsx",
          )) as typeof import("../src/docs/renderDocument.tsx");
          const reg = (await server.ssrLoadModule(
            "/src/docs/registry.ts",
          )) as typeof import("../src/docs/registry.ts");
          if (urlPath === "/sitemap.xml") {
            res.statusCode = 200;
            res.setHeader("Content-Type", "application/xml; charset=utf-8");
            res.end(mod.buildSitemap());
            return;
          }
          if (urlPath === "/robots.txt") {
            res.statusCode = 200;
            res.setHeader("Content-Type", "text/plain; charset=utf-8");
            res.end(mod.buildRobotsTxt());
            return;
          }
          if (urlPath === "/docs") {
            res.statusCode = 302;
            res.setHeader("Location", "/docs/");
            res.end();
            return;
          }
          const match = /^\/docs\/([^/]+?)(\/?)$/.exec(urlPath);
          if (urlPath === "/docs/") {
            const page = reg.docBySlug("");
            if (!page) {
              next();
              return;
            }
            const meta = readMeta();
            const html = mod.renderDocDocument({
              page,
              cssHref: "/src/index.css",
              rootHref: "/",
              shots: devShots(),
              ...meta,
              includeCsp: false,
            });
            res.statusCode = 200;
            res.setHeader("Content-Type", "text/html; charset=utf-8");
            res.end(html);
            return;
          }
          if (match) {
            const slug = match[1] as string;
            const slash = match[2] as string;
            const page = reg.docBySlug(slug);
            if (!page) {
              next();
              return;
            }
            if (!slash) {
              res.statusCode = 302;
              res.setHeader("Location", `/docs/${slug}/`);
              res.end();
              return;
            }
            const meta = readMeta();
            const html = mod.renderDocDocument({
              page,
              cssHref: "/src/index.css",
              rootHref: "/",
              shots: devShots(),
              ...meta,
              includeCsp: false,
            });
            res.statusCode = 200;
            res.setHeader("Content-Type", "text/html; charset=utf-8");
            res.end(html);
            return;
          }
          next();
        } catch (error) {
          next(error);
        }
      });
    },
    async generateBundle(_options, bundle) {
      const assets = Object.values(bundle)
        .filter((entry) => entry.type === "asset")
        .map((entry) => entry.fileName);
      const cssFile = assets.find((file) => /^assets\/index-[^/]+\.css$/.test(file));
      if (!cssFile) {
        throw new Error("docsPlugin: could not find built stylesheet asset assets/index-*.css");
      }

      // Dynamically import rendered docs through Vite's module runner so TSX compiles cleanly.
      const { createServer } = await import("vite");
      const ssr = await createServer({
        root: webRoot,
        logLevel: "error",
        appType: "custom",
        server: { middlewareMode: true, hmr: false },
      });
      try {
        const mod = (await ssr.ssrLoadModule(
          "/src/docs/renderDocument.tsx",
        )) as typeof import("../src/docs/renderDocument.tsx");
        const reg = (await ssr.ssrLoadModule(
          "/src/docs/registry.ts",
        )) as typeof import("../src/docs/registry.ts");
        const meta = readMeta();

        for (const page of reg.DOCS_PAGES) {
          const rootHref = reg.docRootHref(page.slug);
          const fileName = page.slug === "" ? "docs/index.html" : `docs/${page.slug}/index.html`;
          const html = mod.renderDocDocument({
            page,
            cssHref: `${rootHref}${cssFile}`,
            rootHref,
            shots: buildShots(bundle, rootHref),
            ...meta,
            includeCsp: true,
          });
          this.emitFile({ type: "asset", fileName, source: html });
        }

        this.emitFile({ type: "asset", fileName: "sitemap.xml", source: mod.buildSitemap() });
        this.emitFile({ type: "asset", fileName: "robots.txt", source: mod.buildRobotsTxt() });
      } finally {
        await ssr.close();
      }
    },
  };
}
