// Applies the theme chosen with the toggle before the page is drawn, so a dark choice never
// flashes light (src/theme/theme.ts keeps the key and the values in step). A file, not an inline
// script, as the Content-Security-Policy allows scripts from this origin only.
try {
  const theme = localStorage.getItem("parrotfish-theme");
  if (theme === "light" || theme === "dark") document.documentElement.dataset.theme = theme;
} catch {
  // Storage blocked: follow the system.
}
