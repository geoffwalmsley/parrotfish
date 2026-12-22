// The three pages (DESIGN.md, "The flow and the screens"): Home (#180), Load (#22) and the
// analysis workspace (#23, #24). The page is in the URL's hash (`#/`, `#/load`, `#/analysis`), so
// the browser's Back and Forward move between them on any static host, without a server to
// rewrite paths (#25).

import { useSyncExternalStore } from "react";

export type Route = "home" | "load" | "workspace";

const HASHES: Record<Route, string> = { home: "#/", load: "#/load", workspace: "#/analysis" };

/** The page a URL hash shows; anything unknown is Home. */
export function routeOf(hash: string): Route {
  if (hash === HASHES.workspace) return "workspace";
  return hash === HASHES.load ? "load" : "home";
}

/** The hash of a page, for links. */
export function hrefOf(route: Route): string {
  return HASHES[route];
}

/** Opens a page, as a new entry in the browser's history. */
export function navigate(route: Route): void {
  if (window.location.hash !== HASHES[route]) window.location.hash = HASHES[route];
}

function subscribe(listener: () => void): () => void {
  window.addEventListener("hashchange", listener);
  return () => window.removeEventListener("hashchange", listener);
}

/** The page the URL shows, kept up to date with navigation. */
export function useRoute(): Route {
  return useSyncExternalStore(
    subscribe,
    () => routeOf(window.location.hash),
    () => "home" as const,
  );
}
