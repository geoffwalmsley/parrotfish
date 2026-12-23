// Shared types for the static documentation pages built into dist/docs/.
// Keep this folder pure React/TypeScript with no Node or Vite imports so it
// stays usable from both browser tests and the build-time Vite plugin.

import type { ReactNode } from "react";

export type DocGroup = "Start here" | "Using the browser app" | "Reference & code";

export type ShotName = "check" | "restructure" | "workspace" | "fit" | "report" | "surface";

export interface ShotAsset {
  light: string;
  dark: string;
  width: number;
  height: number;
}

export interface DocSection {
  id: string;
  title: string;
}

export interface FaqItem {
  question: string;
  answerText: string;
}

export interface DocRenderContext {
  /** Relative URL back to the site root ("../" on /docs/, "../../" on /docs/<slug>/). */
  rootHref: string;
  /** Relative URL to another documentation page (and optional section anchor). */
  docsHref: (slug: string, hash?: string) => string;
  /** Bundled light and dark screenshots of the built web app. */
  shots: Record<ShotName, ShotAsset>;
  /** Workspace package version read from Cargo.toml. */
  version: string;
  /** Short 7-character commit hash from reference/TROPFISHR_COMMIT. */
  tropfishrCommit: string;
  /** Full 40-character commit hash from reference/TROPFISHR_COMMIT. */
  tropfishrCommitFull: string;
}

export interface DocPage {
  /** "" for /docs/index.html, or the directory name under /docs/. */
  slug: string;
  group: DocGroup;
  navTitle: string;
  title: string;
  metaTitle: string;
  description: string;
  lead: string;
  sections: readonly DocSection[];
  faqItems?: readonly FaqItem[];
  render: (ctx: DocRenderContext) => ReactNode;
}
