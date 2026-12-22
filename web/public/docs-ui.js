// Progressive enhancement for the static documentation pages (/docs/).
// Keeps the strict Content-Security-Policy (no inline scripts, no external requests).
(() => {
  const THEME_KEY = "parrotfish-theme";
  const root = document.documentElement;

  function activeTheme() {
    const chosen = root.dataset.theme;
    if (chosen === "light" || chosen === "dark") return chosen;
    return window.matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light";
  }

  function syncShots(theme) {
    for (const picture of document.querySelectorAll("picture[data-doc-shot]")) {
      const source = picture.querySelector("source");
      const img = picture.querySelector("img");
      const light = picture.getAttribute("data-light");
      const dark = picture.getAttribute("data-dark");
      if (!light || !dark) continue;
      if (source) {
        source.setAttribute("srcset", dark);
        if (theme === "dark") source.setAttribute("media", "all");
        else if (theme === "light") source.setAttribute("media", "not all");
        else source.setAttribute("media", "(prefers-color-scheme: dark)");
      }
      if (img) img.setAttribute("src", theme === "dark" ? dark : light);
    }
  }

  function syncThemeButton(btn) {
    if (!btn) return;
    const other = activeTheme() === "dark" ? "light" : "dark";
    const label = `Switch to the ${other} theme`;
    btn.setAttribute("aria-label", label);
    btn.setAttribute("title", label);
  }

  const themeButton = document.querySelector("[data-theme-toggle]");
  syncShots(activeTheme());
  syncThemeButton(themeButton);

  if (themeButton) {
    themeButton.addEventListener("click", () => {
      const next = activeTheme() === "dark" ? "light" : "dark";
      root.dataset.theme = next;
      try {
        localStorage.setItem(THEME_KEY, next);
      } catch {
        // Storage blocked: apply for this page only.
      }
      syncShots(next);
      syncThemeButton(themeButton);
    });
  }

  const systemDark = window.matchMedia("(prefers-color-scheme: dark)");
  systemDark.addEventListener("change", () => {
    if (!root.dataset.theme) {
      syncShots(activeTheme());
      syncThemeButton(themeButton);
    }
  });

  // Mobile sidebar navigation toggle.
  const navToggle = document.querySelector("[data-nav-toggle]");
  const navPanel = document.querySelector("[data-nav-panel]");
  if (navToggle && navPanel) {
    const closeNav = () => {
      navPanel.classList.add("hidden");
      navToggle.setAttribute("aria-expanded", "false");
    };
    navToggle.addEventListener("click", () => {
      const expanded = navToggle.getAttribute("aria-expanded") === "true";
      navPanel.classList.toggle("hidden", expanded);
      navToggle.setAttribute("aria-expanded", String(!expanded));
    });
    document.addEventListener("keydown", (event) => {
      if (event.key === "Escape" && navToggle.getAttribute("aria-expanded") === "true") {
        closeNav();
        navToggle.focus();
      }
    });
  }

  // Copy buttons for code blocks.
  function fallbackCopy(text) {
    const area = document.createElement("textarea");
    area.value = text;
    area.setAttribute("readonly", "");
    area.style.position = "fixed";
    area.style.opacity = "0";
    document.body.appendChild(area);
    area.select();
    let ok = false;
    try {
      ok = document.execCommand("copy");
    } catch {
      ok = false;
    }
    area.remove();
    return ok;
  }

  for (const button of document.querySelectorAll("[data-copy-code]")) {
    button.addEventListener("click", async () => {
      const wrapper = button.parentElement?.parentElement;
      const code = wrapper?.querySelector("pre code");
      const status = button.parentElement?.querySelector("[data-copy-status]");
      if (!code) return;
      const text = code.textContent ?? "";
      let ok = false;
      try {
        if (navigator.clipboard?.writeText) {
          await navigator.clipboard.writeText(text);
          ok = true;
        } else {
          ok = fallbackCopy(text);
        }
      } catch {
        ok = fallbackCopy(text);
      }
      const message = ok ? "Copied." : "Could not copy; select the code instead.";
      if (status) status.textContent = message;
      const original = button.textContent ?? "Copy";
      if (ok) {
        button.textContent = "Copied";
        window.setTimeout(() => {
          button.textContent = original;
          if (status) status.textContent = "";
        }, 1600);
      }
    });
  }
})();
