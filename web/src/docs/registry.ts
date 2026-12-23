// Static documentation page registry and URL helpers.

import { dataFormatPage } from "./pages/dataFormat";
import { faqPage } from "./pages/faq";
import { fittingMethodsPage } from "./pages/fittingMethods";
import { gettingStartedPage } from "./pages/gettingStarted";
import { glossaryPage } from "./pages/glossary";
import { growthCurvesPage } from "./pages/growthCurves";
import { docsHomePage } from "./pages/index";
import { interpretingResultsPage } from "./pages/interpretingResults";
import { pythonAndApiPage } from "./pages/pythonAndApi";
import { reproducibilityPage } from "./pages/reproducibility";
import { restructuringPage } from "./pages/restructuring";
import type { DocPage } from "./types";

export const SITE_ORIGIN = "https://parrotfish.app";

export const DOCS_PAGES: readonly DocPage[] = [
  docsHomePage,
  gettingStartedPage,
  dataFormatPage,
  restructuringPage,
  growthCurvesPage,
  fittingMethodsPage,
  interpretingResultsPage,
  reproducibilityPage,
  pythonAndApiPage,
  glossaryPage,
  faqPage,
];

export function docBySlug(slug: string): DocPage | undefined {
  return DOCS_PAGES.find((page) => page.slug === slug);
}

/** Canonical public URL for a documentation page. */
export function docCanonicalUrl(slug: string): string {
  return slug === "" ? `${SITE_ORIGIN}/docs/` : `${SITE_ORIGIN}/docs/${slug}/`;
}

/** Site-relative root URL from a docs page ("../" on /docs/, "../../" on /docs/<slug>/). */
export function docRootHref(fromSlug: string): string {
  return fromSlug === "" ? "../" : "../../";
}

/** Pure relative link from one documentation page to another (with optional section hash). */
export function docRelativeHref(fromSlug: string, toSlug: string, hash?: string): string {
  const fragment = hash ? `#${hash}` : "";
  if (fromSlug === toSlug) return fragment || "./";
  if (fromSlug === "") return `./${toSlug}/${fragment}`;
  if (toSlug === "") return `../${fragment}`;
  return `../${toSlug}/${fragment}`;
}
