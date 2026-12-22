// Home's screenshots (#180): the app as built, in light and dark, made by scripts/screenshots.mjs
// (`npm run screenshots`), which also writes each picture's size in CSS pixels (shots.json). They
// are files of this origin, with a hash of their content in their names.

import checkDark from "../assets/landing/check-dark.webp";
import checkLight from "../assets/landing/check-light.webp";
import fitDark from "../assets/landing/fit-dark.webp";
import fitLight from "../assets/landing/fit-light.webp";
import reportDark from "../assets/landing/report-dark.webp";
import reportLight from "../assets/landing/report-light.webp";
import restructureDark from "../assets/landing/restructure-dark.webp";
import restructureLight from "../assets/landing/restructure-light.webp";
import sizes from "../assets/landing/shots.json";
import surfaceDark from "../assets/landing/surface-dark.webp";
import surfaceLight from "../assets/landing/surface-light.webp";
import workspaceDark from "../assets/landing/workspace-dark.webp";
import workspaceLight from "../assets/landing/workspace-light.webp";

export interface Shot {
  light: string;
  dark: string;
  /** Its size in CSS pixels (the files are twice that). */
  width: number;
  height: number;
}

export type ShotName = keyof typeof sizes;

export const SHOTS: Record<ShotName, Shot> = {
  check: { light: checkLight, dark: checkDark, ...sizes.check },
  restructure: { light: restructureLight, dark: restructureDark, ...sizes.restructure },
  workspace: { light: workspaceLight, dark: workspaceDark, ...sizes.workspace },
  fit: { light: fitLight, dark: fitDark, ...sizes.fit },
  report: { light: reportLight, dark: reportDark, ...sizes.report },
  surface: { light: surfaceLight, dark: surfaceDark, ...sizes.surface },
};
