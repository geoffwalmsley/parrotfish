// The light and dark themes (DESIGN.md, "Colour"). The app follows the system until the user picks
// a theme with the toggle; the choice is the only thing the app stores (localStorage). The choice
// is the `data-theme` attribute on <html>, which tokens.css reads; public/theme-init.js applies a
// stored choice before the first paint.

import { useCallback, useSyncExternalStore } from "react";

export type Theme = "light" | "dark";

/** The localStorage key of the theme chosen with the toggle (also in public/theme-init.js). */
export const THEME_STORAGE_KEY = "parrotfish-theme";

const DARK_QUERY = "(prefers-color-scheme: dark)";

/** The theme chosen with the toggle, if any: the `data-theme` attribute on <html>. */
export function chosenTheme(): Theme | null {
  const value = document.documentElement.dataset.theme;
  return value === "light" || value === "dark" ? value : null;
}

/** The system's theme. */
export function systemTheme(): Theme {
  return window.matchMedia?.(DARK_QUERY).matches ? "dark" : "light";
}

/** The theme in use: the one chosen, or else the system's. */
export function currentTheme(): Theme {
  return chosenTheme() ?? systemTheme();
}

/** Chooses a theme and remembers it; `null` goes back to following the system. */
export function chooseTheme(theme: Theme | null): void {
  const root = document.documentElement;
  if (theme === null) delete root.dataset.theme;
  else root.dataset.theme = theme;
  try {
    if (theme === null) localStorage.removeItem(THEME_STORAGE_KEY);
    else localStorage.setItem(THEME_STORAGE_KEY, theme);
  } catch {
    // Storage blocked (a private window, a policy): the choice lasts for this page only.
  }
  notify();
}

const listeners = new Set<() => void>();

function notify() {
  for (const listener of listeners) listener();
}

function subscribe(listener: () => void): () => void {
  listeners.add(listener);
  const media = window.matchMedia?.(DARK_QUERY);
  media?.addEventListener("change", listener);
  return () => {
    listeners.delete(listener);
    media?.removeEventListener("change", listener);
  };
}

/**
 * The theme in use, kept up to date with the toggle and the system, and the toggle itself, which
 * switches to the other theme and remembers it.
 */
export function useTheme(): { theme: Theme; toggle: () => void } {
  const theme = useSyncExternalStore(subscribe, currentTheme, () => "light" as const);
  const toggle = useCallback(() => chooseTheme(currentTheme() === "dark" ? "light" : "dark"), []);
  return { theme, toggle };
}
