// Renders a documentation page to a complete, standalone HTML document, plus sitemap and robots.

import { renderToStaticMarkup } from "react-dom/server";
import { CONTENT_SECURITY_POLICY } from "../csp.ts";
import { DocShell } from "./layout";
import { DOCS_PAGES, docCanonicalUrl, docRelativeHref, SITE_ORIGIN } from "./registry";
import type { DocPage, DocRenderContext, ShotAsset, ShotName } from "./types";

function escapeHtml(text: string): string {
  return text
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;");
}

/** Serialise JSON-LD without allowing `</script>` termination. */
function safeJsonLd(data: unknown): string {
  return JSON.stringify(data).replaceAll("<", "\\u003c");
}

function buildJsonLd(page: DocPage): unknown[] {
  const url = docCanonicalUrl(page.slug);
  const crumbs = [
    { "@type": "ListItem", position: 1, name: "parrotfish", item: `${SITE_ORIGIN}/` },
    { "@type": "ListItem", position: 2, name: "Documentation", item: docCanonicalUrl("") },
  ];
  if (page.slug !== "") {
    crumbs.push({ "@type": "ListItem", position: 3, name: page.navTitle, item: url });
  }
  const graph: unknown[] = [
    {
      "@context": "https://schema.org",
      "@type": "BreadcrumbList",
      itemListElement: crumbs,
    },
    {
      "@context": "https://schema.org",
      "@type": "TechArticle",
      headline: page.title,
      description: page.description,
      url,
      inLanguage: "en",
      isPartOf: {
        "@type": "WebSite",
        name: "parrotfish",
        url: `${SITE_ORIGIN}/`,
      },
      publisher: {
        "@type": "Organization",
        name: "parrotfish",
        url: "https://github.com/geoffwalmsley/parrotfish",
      },
    },
  ];
  if (page.faqItems && page.faqItems.length > 0) {
    graph.push({
      "@context": "https://schema.org",
      "@type": "FAQPage",
      mainEntity: page.faqItems.map((item) => ({
        "@type": "Question",
        name: item.question,
        acceptedAnswer: {
          "@type": "Answer",
          text: item.answerText,
        },
      })),
    });
  }
  return graph;
}

export interface RenderDocOptions {
  page: DocPage;
  cssHref: string;
  rootHref: string;
  shots: Record<ShotName, ShotAsset>;
  version: string;
  tropfishrCommit: string;
  tropfishrCommitFull: string;
  includeCsp: boolean;
}

/** Produce a full HTML5 document string for one documentation page. */
export function renderDocDocument(options: RenderDocOptions): string {
  const { page, cssHref, rootHref, shots, version, tropfishrCommit, tropfishrCommitFull } = options;
  const ctx: DocRenderContext = {
    rootHref,
    docsHref: (slug, hash) => docRelativeHref(page.slug, slug, hash),
    shots,
    version,
    tropfishrCommit,
    tropfishrCommitFull,
  };
  const body = renderToStaticMarkup(<DocShell page={page} ctx={ctx} />);
  const canonical = docCanonicalUrl(page.slug);
  const cspTag = options.includeCsp
    ? `    <meta http-equiv="Content-Security-Policy" content="${escapeHtml(CONTENT_SECURITY_POLICY)}" />\n`
    : "";
  const ldTags = buildJsonLd(page)
    .map((entry) => `    <script type="application/ld+json">${safeJsonLd(entry)}</script>`)
    .join("\n");

  return [
    "<!doctype html>",
    '<html lang="en">',
    "  <head>",
    `${cspTag}    <meta charset="utf-8" />`,
    '    <meta name="viewport" content="width=device-width, initial-scale=1" />',
    '    <meta name="color-scheme" content="light dark" />',
    `    <meta name="description" content="${escapeHtml(page.description)}" />`,
    `    <title>${escapeHtml(page.metaTitle)}</title>`,
    `    <link rel="canonical" href="${escapeHtml(canonical)}" />`,
    '    <meta property="og:site_name" content="parrotfish" />',
    '    <meta property="og:type" content="article" />',
    `    <meta property="og:title" content="${escapeHtml(page.metaTitle)}" />`,
    `    <meta property="og:description" content="${escapeHtml(page.description)}" />`,
    `    <meta property="og:url" content="${escapeHtml(canonical)}" />`,
    `    <link rel="icon" href="${escapeHtml(`${rootHref}favicon.svg`)}" type="image/svg+xml" />`,
    `    <link rel="stylesheet" href="${escapeHtml(cssHref)}" />`,
    `    <script src="${escapeHtml(`${rootHref}theme-init.js`)}"></script>`,
    `    <script src="${escapeHtml(`${rootHref}docs-ui.js`)}" defer></script>`,
    ldTags,
    "  </head>",
    "  <body>",
    `    ${body}`,
    "  </body>",
    "</html>",
    "",
  ].join("\n");
}

/** XML sitemap listing the landing page and every static documentation page. */
export function buildSitemap(): string {
  const urls = [`${SITE_ORIGIN}/`, ...DOCS_PAGES.map((page) => docCanonicalUrl(page.slug))];
  const entries = urls.map((url) => `  <url><loc>${escapeHtml(url)}</loc></url>`).join("\n");
  return [
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">',
    entries,
    "</urlset>",
    "",
  ].join("\n");
}

/** robots.txt allowing indexing and pointing crawlers to sitemap.xml. */
export function buildRobotsTxt(): string {
  return ["User-agent: *", "Allow: /", "", `Sitemap: ${SITE_ORIGIN}/sitemap.xml`, ""].join("\n");
}
