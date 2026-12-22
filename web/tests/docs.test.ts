// Unit tests for the static documentation pages (/docs/), sitemap, robots.txt, and docs-ui.js.

import { readFileSync } from "node:fs";
import { describe, expect, test } from "vitest";
import { DOCS_PAGES, docCanonicalUrl, docRootHref, SITE_ORIGIN } from "../src/docs/registry.ts";
import { buildRobotsTxt, buildSitemap, renderDocDocument } from "../src/docs/renderDocument.tsx";
import type { ShotAsset, ShotName } from "../src/docs/types.ts";
import { THEME_STORAGE_KEY } from "../src/theme/theme.ts";

const SHOTS: Record<ShotName, ShotAsset> = {
  check: {
    light: "../assets/check-light.webp",
    dark: "../assets/check-dark.webp",
    width: 900,
    height: 800,
  },
  restructure: {
    light: "../assets/restructure-light.webp",
    dark: "../assets/restructure-dark.webp",
    width: 960,
    height: 800,
  },
  workspace: {
    light: "../assets/workspace-light.webp",
    dark: "../assets/workspace-dark.webp",
    width: 1280,
    height: 800,
  },
  fit: {
    light: "../assets/fit-light.webp",
    dark: "../assets/fit-dark.webp",
    width: 640,
    height: 320,
  },
  report: {
    light: "../assets/report-light.webp",
    dark: "../assets/report-dark.webp",
    width: 320,
    height: 420,
  },
  surface: {
    light: "../assets/surface-light.webp",
    dark: "../assets/surface-dark.webp",
    width: 640,
    height: 600,
  },
};

function renderPage(slug: string, includeCsp = true): string {
  const page = DOCS_PAGES.find((p) => p.slug === slug);
  if (!page) throw new Error(`missing page ${slug}`);
  const rootHref = docRootHref(slug);
  return renderDocDocument({
    page,
    cssHref: `${rootHref}assets/index.css`,
    rootHref,
    shots: SHOTS,
    version: "0.1.0",
    tropfishrCommit: "f64e2c1",
    tropfishrCommitFull: "f64e2c1d7524df498ace0eaf46c34b324242761a",
    includeCsp,
  });
}

const rendered = new Map(DOCS_PAGES.map((page) => [page.slug, renderPage(page.slug)]));

function idsOf(html: string): Set<string> {
  const ids = new Set<string>();
  for (const match of html.matchAll(/\sid="([^"]+)"/g)) {
    ids.add(match[1] as string);
  }
  return ids;
}

describe("static documentation pages", () => {
  test("there are 11 pages with unique slugs, meta titles, and descriptions", () => {
    expect(DOCS_PAGES).toHaveLength(11);
    const slugs = new Set(DOCS_PAGES.map((p) => p.slug));
    const titles = new Set(DOCS_PAGES.map((p) => p.metaTitle));
    const descriptions = new Set(DOCS_PAGES.map((p) => p.description));
    expect(slugs.size).toBe(DOCS_PAGES.length);
    expect(titles.size).toBe(DOCS_PAGES.length);
    expect(descriptions.size).toBe(DOCS_PAGES.length);
    for (const page of DOCS_PAGES) {
      expect(page.description.length, page.slug).toBeGreaterThanOrEqual(80);
      expect(page.description.length, page.slug).toBeLessThanOrEqual(280);
    }
  });

  test.each(DOCS_PAGES.map((p) => p.slug || "(index)"))(
    "%s has valid HTML head, canonical URL, Open Graph, CSP, and JSON-LD",
    (label) => {
      const slug = label === "(index)" ? "" : label;
      const html = rendered.get(slug) as string;
      expect(html.startsWith('<!doctype html>\n<html lang="en">')).toBe(true);
      expect(html).toContain('<meta http-equiv="Content-Security-Policy"');
      expect(html).toContain("connect-src 'self'");
      expect(html).toContain(`<link rel="canonical" href="${docCanonicalUrl(slug)}" />`);
      expect(html).toContain('<meta property="og:site_name" content="parrotfish" />');
      expect(html).toContain('<meta property="og:type" content="article" />');
      expect(html).toContain(`<meta property="og:url" content="${docCanonicalUrl(slug)}" />`);

      const ldBlocks = [
        ...html.matchAll(/<script type="application\/ld\+json">([\s\S]*?)<\/script>/g),
      ].map((m) => JSON.parse(m[1] as string) as { "@type": string });
      expect(ldBlocks.map((b) => b["@type"])).toContain("BreadcrumbList");
      expect(ldBlocks.map((b) => b["@type"])).toContain("TechArticle");
      if (slug === "faq") {
        expect(ldBlocks.map((b) => b["@type"])).toContain("FAQPage");
      }
    },
  );

  test.each(DOCS_PAGES.map((p) => p.slug || "(index)"))(
    "%s keeps sections synced, valid heading order, and unique IDs",
    (label) => {
      const slug = label === "(index)" ? "" : label;
      const page = DOCS_PAGES.find((p) => p.slug === slug);
      if (!page) throw new Error(`missing page ${label}`);
      const html = rendered.get(slug) as string;

      // No duplicate IDs
      const seen = new Set<string>();
      for (const match of html.matchAll(/\sid="([^"]+)"/g)) {
        const id = match[1] as string;
        expect(seen.has(id), `duplicate id "${id}" on ${label}`).toBe(false);
        seen.add(id);
      }

      // Every declared section ID exists, and every article <h2> matches page.sections
      const articleMatch = /<article[^>]*>([\s\S]*?)<\/article>/.exec(html);
      if (!articleMatch) throw new Error(`missing <article> on ${label}`);
      const article = articleMatch[1] as string;
      const h2Ids = [...article.matchAll(/<h2[^>]*id="([^"]+)"/g)].map((m) => m[1] as string);
      expect(h2Ids).toEqual(page.sections.map((s) => s.id));

      // Exactly one h1, never skipping heading levels inside article
      const levels = [...article.matchAll(/<h([1-6])\b/g)].map((m) => Number(m[1]));
      expect(levels.filter((l) => l === 1)).toHaveLength(1);
      for (let i = 1; i < levels.length; i++) {
        expect(
          (levels[i] as number) - (levels[i - 1] as number),
          `heading jump on ${label}: h${levels[i - 1]} -> h${levels[i]}`,
        ).toBeLessThanOrEqual(1);
      }
    },
  );

  test("all relative internal links and section anchors resolve to real pages", () => {
    const pageIds = new Map(DOCS_PAGES.map((p) => [p.slug, idsOf(rendered.get(p.slug) as string)]));
    for (const page of DOCS_PAGES) {
      const html = rendered.get(page.slug) as string;
      const basePath = page.slug === "" ? "/docs/" : `/docs/${page.slug}/`;
      for (const match of html.matchAll(/<a\b[^>]*\shref="([^"]+)"/gi)) {
        const href = match[1] as string;
        if (href.startsWith("https://")) continue;
        if (href.startsWith("#")) {
          const id = href.slice(1);
          expect(pageIds.get(page.slug)?.has(id), `${page.slug}: missing anchor #${id}`).toBe(true);
          continue;
        }
        const resolved = new URL(href, `${SITE_ORIGIN}${basePath}`);
        expect(resolved.origin).toBe(SITE_ORIGIN);
        if (resolved.pathname === "/" || resolved.pathname === "/index.html") {
          expect(["", "#/load"]).toContain(resolved.hash);
          continue;
        }
        expect(
          resolved.pathname.startsWith("/docs/"),
          `${page.slug}: unexpected relative href ${href} -> ${resolved.pathname}`,
        ).toBe(true);
        const targetSlug = resolved.pathname.replace(/^\/docs\//, "").replace(/\/$/, "");
        expect(pageIds.has(targetSlug), `${page.slug}: broken link ${href}`).toBe(true);
        if (resolved.hash) {
          const id = resolved.hash.slice(1);
          expect(pageIds.get(targetSlug)?.has(id), `${page.slug}: broken anchor ${href}`).toBe(
            true,
          );
        }
      }
    }
  });

  test("pages reference no external subresources or executable inline scripts", () => {
    for (const page of DOCS_PAGES) {
      const html = rendered.get(page.slug) as string;
      for (const match of html.matchAll(/<(?:img|script|source)[^>]+(?:src|srcset)="([^"]+)"/gi)) {
        const src = match[1] as string;
        expect(src.startsWith("http"), `${page.slug}: external subresource ${src}`).toBe(false);
        expect(src.startsWith("//"), `${page.slug}: protocol-relative subresource ${src}`).toBe(
          false,
        );
      }
      for (const match of html.matchAll(/<link[^>]+rel="stylesheet"[^>]+href="([^"]+)"/gi)) {
        const href = match[1] as string;
        expect(href.startsWith("http"), `${page.slug}: external stylesheet ${href}`).toBe(false);
      }
      for (const match of html.matchAll(/<script\b([^>]*)>([\s\S]*?)<\/script>/gi)) {
        const attrs = match[1] as string;
        const body = (match[2] as string).trim();
        if (!attrs.includes("src=") && body.length > 0) {
          expect(attrs, `${page.slug}: inline executable script`).toContain(
            'type="application/ld+json"',
          );
        }
      }
    }
  });

  test("public/docs-ui.js has no external URLs and matches the shared theme storage key", () => {
    const script = readFileSync(new URL("../public/docs-ui.js", import.meta.url), "utf8");
    expect(script).toContain(`const THEME_KEY = "${THEME_STORAGE_KEY}";`);
    expect(script).not.toMatch(/(https?:)?\/\/[a-z0-9.-]+\.[a-z]/i);
  });

  test("sitemap.xml and robots.txt list the landing page and every docs page", () => {
    const sitemap = buildSitemap();
    expect(sitemap).toContain(`<loc>${SITE_ORIGIN}/</loc>`);
    for (const page of DOCS_PAGES) {
      expect(sitemap).toContain(`<loc>${docCanonicalUrl(page.slug)}</loc>`);
    }
    const robots = buildRobotsTxt();
    expect(robots).toContain("Allow: /");
    expect(robots).toContain(`Sitemap: ${SITE_ORIGIN}/sitemap.xml`);
  });
});
