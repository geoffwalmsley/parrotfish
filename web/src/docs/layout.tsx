// Shared page shell for the static documentation HTML pages.
// Follows DESIGN.md's 48px app bar, token palette, typography, and accessible landmarks.

import type { ReactNode } from "react";
import { DOCS_PAGES } from "./registry";
import type { DocGroup, DocPage, DocRenderContext } from "./types";

const REPOSITORY = "https://github.com/geoffwalmsley/parrotfish";
const GROUPS: readonly DocGroup[] = ["Start here", "Using the browser app", "Reference & code"];

function Logo({ size = 22 }: { size?: number }) {
  return (
    <svg width={size} height={size} viewBox="0 0 24 24" aria-hidden="true" focusable="false">
      <path
        d="M2 12c3-5 8-7 13-6 2 .4 4 1.6 5.5 3L23 7v10l-2.5-2c-1.5 1.4-3.5 2.6-5.5 3-5 1-10-1-13-6z"
        fill="var(--color-accent)"
      />
      <circle cx="7" cy="11" r="1.3" fill="var(--color-surface)" />
      <path
        d="M11 8.5c1 2 1 5 0 7M14.5 8c1 2.5 1 5.5 0 8"
        stroke="var(--color-surface)"
        strokeWidth="1.2"
        fill="none"
      />
    </svg>
  );
}

function LockIcon() {
  return (
    <svg
      width="14"
      height="14"
      viewBox="0 0 16 16"
      fill="none"
      stroke="currentColor"
      strokeWidth="1.6"
      aria-hidden="true"
      focusable="false"
      className="text-success"
    >
      <rect x="3" y="7" width="10" height="7" rx="1.5" />
      <path d="M5.5 7V5a2.5 2.5 0 0 1 5 0v2" />
    </svg>
  );
}

function MenuIcon() {
  return (
    <svg
      width="16"
      height="16"
      viewBox="0 0 16 16"
      fill="none"
      stroke="currentColor"
      strokeWidth="1.6"
      aria-hidden="true"
      focusable="false"
    >
      <path d="M2.5 4h11M2.5 8h11M2.5 12h11" />
    </svg>
  );
}

function SunIcon() {
  return (
    <svg
      width="16"
      height="16"
      viewBox="0 0 16 16"
      fill="none"
      stroke="currentColor"
      strokeWidth="1.5"
      aria-hidden="true"
      focusable="false"
      data-icon-sun=""
    >
      <circle cx="8" cy="8" r="3" />
      <path d="M8 1.5v1.5M8 13v1.5M1.5 8H3M13 8h1.5M3.4 3.4l1.06 1.06M11.54 11.54l1.06 1.06M3.4 12.6l1.06-1.06M11.54 4.46l1.06-1.06" />
    </svg>
  );
}

function MoonIcon() {
  return (
    <svg
      width="16"
      height="16"
      viewBox="0 0 16 16"
      fill="none"
      stroke="currentColor"
      strokeWidth="1.5"
      aria-hidden="true"
      focusable="false"
      data-icon-moon=""
    >
      <path d="M13.5 9.5A5.5 5.5 0 0 1 6.5 2.5a5.5 5.5 0 1 0 7 7z" />
    </svg>
  );
}

function SidebarNav({ page, ctx }: { page: DocPage; ctx: DocRenderContext }) {
  return (
    <nav aria-label="Documentation" className="grid gap-5">
      {GROUPS.map((group) => {
        const items = DOCS_PAGES.filter((p) => p.group === group);
        return (
          <div key={group}>
            <p className="group-label m-0 mb-1.5 px-2">{group}</p>
            <ul className="m-0 grid list-none gap-0.5 p-0">
              {items.map((item) => {
                const current = item.slug === page.slug;
                return (
                  <li key={item.slug || "index"}>
                    <a
                      href={ctx.docsHref(item.slug)}
                      aria-current={current ? "page" : undefined}
                      className={`block rounded-control px-2 py-1.5 text-sm no-underline ${
                        current
                          ? "bg-accent-soft font-semibold text-accent"
                          : "text-text hover:bg-surface-sunken"
                      }`}
                    >
                      {item.navTitle}
                    </a>
                  </li>
                );
              })}
            </ul>
          </div>
        );
      })}
      <div className="rounded-panel border border-border bg-surface p-3 text-xs">
        <p className="m-0 font-semibold text-text">Run it in your browser</p>
        <p className="m-0 mt-1 text-text-muted">
          No installation, and your data never leaves your computer.
        </p>
        <div className="mt-2.5 flex flex-col gap-1.5">
          <a
            href={ctx.rootHref}
            className="inline-flex h-8 items-center justify-center rounded-control border border-border-strong bg-surface px-3 text-xs font-medium text-text no-underline hover:bg-surface-sunken"
          >
            Open a demo
          </a>
          <a
            href={`${ctx.rootHref}#/load`}
            className="inline-flex h-8 items-center justify-center rounded-control bg-accent px-3 text-xs font-medium text-on-accent no-underline hover:bg-accent-hover"
          >
            Load your CSV
          </a>
        </div>
      </div>
    </nav>
  );
}

export function DocShell({
  page,
  ctx,
  children,
}: {
  page: DocPage;
  ctx: DocRenderContext;
  children?: ReactNode;
}) {
  const index = DOCS_PAGES.findIndex((p) => p.slug === page.slug);
  const prev = index > 0 ? DOCS_PAGES[index - 1] : null;
  const next = index >= 0 && index < DOCS_PAGES.length - 1 ? DOCS_PAGES[index + 1] : null;
  return (
    <div className="flex min-h-screen flex-col bg-page text-text">
      <a
        href="#doc-content"
        className="sr-only focus:not-sr-only focus:fixed focus:top-2 focus:left-2 focus:z-50 focus:rounded-control focus:bg-surface focus:px-3 focus:py-2 focus:text-sm focus:text-text focus:shadow-overlay"
      >
        Skip to content
      </a>
      <header className="sticky top-0 z-20 flex min-h-12 flex-wrap items-center gap-x-4 gap-y-1 border-b border-border bg-surface px-4 py-2 lg:h-12 lg:flex-nowrap lg:py-0">
        <button
          type="button"
          data-nav-toggle=""
          aria-expanded="false"
          aria-controls="docs-sidebar"
          aria-label="Toggle documentation menu"
          className="inline-grid size-8 place-items-center rounded-control border border-border-strong bg-surface text-text hover:bg-surface-sunken lg:hidden"
        >
          <MenuIcon />
        </button>
        <a
          href={ctx.rootHref}
          className="flex items-center gap-2 rounded-control text-md text-text no-underline"
          style={{ letterSpacing: "-0.01em" }}
        >
          <Logo />
          <span>parrotfish</span>
        </a>
        <a
          href={ctx.docsHref("")}
          className="border-l border-border pl-4 text-sm font-semibold text-text-muted no-underline hover:text-text hover:underline"
        >
          Documentation
        </a>
        <div className="flex-1" />
        <span className="hidden items-center gap-1.5 whitespace-nowrap text-sm text-text-muted sm:inline-flex">
          <LockIcon />
          Runs in your browser. Nothing is uploaded.
        </span>
        <a
          href={`${ctx.rootHref}#/load`}
          className="whitespace-nowrap rounded-control text-sm text-accent no-underline hover:text-accent-hover hover:underline"
        >
          Open app
        </a>
        <button
          type="button"
          data-theme-toggle=""
          aria-label="Switch colour theme"
          title="Switch colour theme"
          className="inline-grid size-8 place-items-center rounded-control border border-transparent text-text-muted hover:bg-surface-sunken hover:text-text"
        >
          <SunIcon />
          <MoonIcon />
        </button>
      </header>

      <div className="mx-auto w-full max-w-[1320px] flex-1 px-4 sm:px-6 lg:grid lg:grid-cols-[248px_minmax(0,1fr)] lg:gap-8 xl:grid-cols-[248px_minmax(0,1fr)_220px]">
        <aside
          id="docs-sidebar"
          data-nav-panel=""
          className="hidden border-b border-border py-5 lg:block lg:border-r lg:border-b-0 lg:py-8 lg:pr-5"
        >
          <div className="lg:sticky lg:top-16 lg:max-h-[calc(100vh-5rem)] lg:overflow-y-auto lg:pb-6">
            <SidebarNav page={page} ctx={ctx} />
          </div>
        </aside>

        <main id="doc-content" className="min-w-0 py-8 lg:py-10">
          <nav aria-label="Breadcrumb" className="mb-4 text-xs text-text-muted">
            <ol className="m-0 flex list-none flex-wrap items-center gap-1.5 p-0">
              <li>
                <a href={ctx.rootHref} className="text-text-muted no-underline hover:underline">
                  Home
                </a>
              </li>
              <li aria-hidden="true">/</li>
              <li>
                {page.slug === "" ? (
                  <span aria-current="page" className="text-text">
                    Documentation
                  </span>
                ) : (
                  <a
                    href={ctx.docsHref("")}
                    className="text-text-muted no-underline hover:underline"
                  >
                    Documentation
                  </a>
                )}
              </li>
              {page.slug !== "" ? (
                <>
                  <li aria-hidden="true">/</li>
                  <li aria-current="page" className="text-text">
                    {page.navTitle}
                  </li>
                </>
              ) : null}
            </ol>
          </nav>

          <article className="max-w-[760px]">
            <h1 className="m-0 text-3xl text-text" style={{ letterSpacing: "-0.02em" }}>
              {page.title}
            </h1>
            <p className="mt-3 mb-0 text-md font-normal leading-relaxed text-text-muted">
              {page.lead}
            </p>

            {page.sections.length > 0 ? (
              <details className="mt-6 rounded-panel border border-border bg-surface p-3 xl:hidden">
                <summary className="cursor-pointer text-sm font-semibold text-text">
                  On this page
                </summary>
                <nav aria-label="On this page (compact)" className="mt-2">
                  <ul className="m-0 grid list-none gap-1 p-0 text-sm">
                    {page.sections.map((section) => (
                      <li key={section.id}>
                        <a
                          href={`#${section.id}`}
                          className="text-text-muted no-underline hover:text-text hover:underline"
                        >
                          {section.title}
                        </a>
                      </li>
                    ))}
                  </ul>
                </nav>
              </details>
            ) : null}

            <div className="mt-8">{children ?? page.render(ctx)}</div>

            {prev || next ? (
              <nav
                aria-label="Page navigation"
                className="mt-12 grid gap-3 border-t border-border pt-6 sm:grid-cols-2"
              >
                {prev ? (
                  <a
                    href={ctx.docsHref(prev.slug)}
                    className="flex flex-col rounded-panel border border-border bg-surface px-4 py-3 text-left no-underline hover:bg-surface-sunken"
                  >
                    <span className="text-xs text-text-muted">Previous</span>
                    <span className="mt-0.5 text-sm font-semibold text-accent">
                      {prev.navTitle}
                    </span>
                  </a>
                ) : (
                  <span className="hidden sm:block" />
                )}
                {next ? (
                  <a
                    href={ctx.docsHref(next.slug)}
                    className="flex flex-col rounded-panel border border-border bg-surface px-4 py-3 text-left no-underline hover:bg-surface-sunken sm:items-end sm:text-right"
                  >
                    <span className="text-xs text-text-muted">Next</span>
                    <span className="mt-0.5 text-sm font-semibold text-accent">
                      {next.navTitle}
                    </span>
                  </a>
                ) : null}
              </nav>
            ) : null}
          </article>
        </main>

        <aside aria-label="Table of contents" className="hidden py-10 xl:block">
          {page.sections.length > 0 ? (
            <nav aria-label="On this page" className="sticky top-16">
              <p className="group-label m-0 mb-2">On this page</p>
              <ul className="m-0 grid list-none gap-1.5 border-l border-border p-0 pl-3 text-xs">
                {page.sections.map((section) => (
                  <li key={section.id}>
                    <a
                      href={`#${section.id}`}
                      className="text-text-muted no-underline hover:text-text hover:underline"
                    >
                      {section.title}
                    </a>
                  </li>
                ))}
              </ul>
            </nav>
          ) : null}
        </aside>
      </div>

      <footer className="flex flex-wrap justify-center gap-x-4 gap-y-1 border-t border-border bg-surface p-4 text-xs text-text-muted">
        <span>parrotfish {ctx.version}</span>
        <span>
          TropFishR <span className="font-mono">{ctx.tropfishrCommit}</span>
        </span>
        <a className="text-text-muted no-underline hover:underline" href={ctx.rootHref}>
          Home
        </a>
        <a className="text-text-muted no-underline hover:underline" href={`${ctx.rootHref}#/load`}>
          Load data
        </a>
        <a className="text-text-muted no-underline hover:underline" href={ctx.docsHref("")}>
          Documentation
        </a>
        <a className="text-text-muted no-underline hover:underline" href={REPOSITORY}>
          Source and licence (GPL-3)
        </a>
        <a
          className="text-text-muted no-underline hover:underline"
          href={`${REPOSITORY}/blob/main/TECHNICAL.md`}
        >
          How it matches R
        </a>
      </footer>
    </div>
  );
}
