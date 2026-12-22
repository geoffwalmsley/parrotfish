// Reusable, token-only building blocks for the static documentation pages.
// Every colour comes from DESIGN.md's 34 tokens mapped in src/index.css.

import type { ReactNode } from "react";
import type { DocRenderContext, ShotName } from "./types";

/** Inline code for R identifiers, filenames, flags, and literal values. */
export function Code({ children }: { children: ReactNode }) {
  return (
    <code className="rounded-[4px] bg-surface-sunken px-1 py-0.5 font-mono text-[0.9em] text-text">
      {children}
    </code>
  );
}

/** Monospace R/parrotfish symbol without a pill background (for tables and compact lists). */
export function RName({ children }: { children: ReactNode }) {
  return <span className="font-mono text-[0.92em]">{children}</span>;
}

/** Standard paragraph matching the documentation body rhythm. */
export function P({ children }: { children: ReactNode }) {
  return <p className="my-3.5 text-base leading-relaxed text-text">{children}</p>;
}

/** Bullet list with consistent spacing. */
export function BulletList({ children }: { children: ReactNode }) {
  return <ul className="my-3.5 list-disc space-y-1.5 pl-5 text-base text-text">{children}</ul>;
}

/** Numbered list with consistent spacing. */
export function StepList({ children }: { children: ReactNode }) {
  return <ol className="my-3.5 list-decimal space-y-2 pl-5 text-base text-text">{children}</ol>;
}

/** Top-level section heading inside a doc article; matches an entry in page.sections. */
export function SectionHeading({ id, children }: { id: string; children: ReactNode }) {
  return (
    <h2
      id={id}
      className="mt-10 scroll-mt-16 border-t border-border pt-6 text-xl text-text first:mt-0 first:border-t-0 first:pt-0"
    >
      {children}
    </h2>
  );
}

/** Second-level heading inside a section. */
export function SubHeading({ id, children }: { id?: string; children: ReactNode }) {
  return (
    <h3 id={id} className="mt-6 scroll-mt-16 text-md text-text">
      {children}
    </h3>
  );
}

/** Highlighted note, tip, or caution box (uses <p> for title so heading order stays intact). */
export function Callout({
  tone = "note",
  title,
  children,
}: {
  tone?: "note" | "tip" | "warning";
  title: string;
  children: ReactNode;
}) {
  const styles = {
    note: "border-accent bg-surface-sunken",
    tip: "border-success bg-success-soft",
    warning: "border-warning bg-warning-soft",
  }[tone];
  return (
    <aside className={`my-5 rounded-panel border-l-4 px-4 py-3 text-sm text-text ${styles}`}>
      <p className="m-0 font-semibold">{title}</p>
      <div className="mt-1 space-y-2">{children}</div>
    </aside>
  );
}

/** Copyable code block with keyboard-scrollable region for wide lines. */
export function CodeBlock({ lang, code, label }: { lang: string; code: string; label: string }) {
  return (
    <div className="my-4 overflow-hidden rounded-panel border border-border bg-surface">
      <div className="flex items-center justify-between gap-2 border-b border-border bg-surface-sunken px-3 py-1.5">
        <span className="font-mono text-xs text-text-muted">{lang}</span>
        <button
          type="button"
          data-copy-code=""
          aria-label={`Copy ${label}`}
          className="inline-flex min-h-6 items-center rounded-control border border-border-strong bg-surface px-2 text-xs font-medium text-text hover:bg-surface-sunken"
        >
          Copy
        </button>
        <span className="sr-only" aria-live="polite" data-copy-status="" />
      </div>
      <section
        // biome-ignore lint/a11y/noNoninteractiveTabindex: scrollable code block must be keyboard reachable
        tabIndex={0}
        aria-label={label}
        className="overflow-x-auto bg-surface-sunken px-3.5 py-3 -outline-offset-2"
      >
        <pre className="m-0 font-mono text-[12.5px] leading-relaxed whitespace-pre text-text">
          <code>{code}</code>
        </pre>
      </section>
    </div>
  );
}

/** Accessible, horizontally scrollable data table. */
export function DocTable({
  caption,
  headers,
  rows,
}: {
  caption: string;
  headers: readonly string[];
  rows: readonly (readonly ReactNode[])[];
}) {
  return (
    <section
      // biome-ignore lint/a11y/noNoninteractiveTabindex: scrollable table must be keyboard reachable
      tabIndex={0}
      aria-label={caption}
      className="my-4 overflow-x-auto rounded-panel border border-border bg-surface -outline-offset-2"
    >
      <table className="w-full border-collapse text-left text-sm">
        <caption className="sr-only">{caption}</caption>
        <thead className="bg-surface-sunken">
          <tr>
            {headers.map((header) => (
              <th
                key={header}
                scope="col"
                className="border-b border-border px-3 py-2 text-xs font-semibold text-text-muted whitespace-nowrap"
              >
                {header}
              </th>
            ))}
          </tr>
        </thead>
        <tbody>
          {rows.map((cells, rowIndex) => (
            // biome-ignore lint/suspicious/noArrayIndexKey: static documentation table rows
            <tr key={rowIndex} className="border-b border-border last:border-b-0">
              {cells.map((cell, cellIndex) => (
                <td
                  // biome-ignore lint/suspicious/noArrayIndexKey: static documentation table cells
                  key={cellIndex}
                  className="px-3 py-2 align-top text-text"
                >
                  {cell}
                </td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </section>
  );
}

/** Mathematical equation block set in monospace for crisp offline rendering. */
export function Formula({
  label,
  expression,
  note,
}: {
  label: string;
  expression: string;
  note?: ReactNode;
}) {
  return (
    <div className="my-4">
      <section
        // biome-ignore lint/a11y/noNoninteractiveTabindex: wide formulas scroll horizontally on narrow screens
        tabIndex={0}
        aria-label={label}
        className="overflow-x-auto rounded-panel border border-border bg-surface-sunken px-4 py-3 -outline-offset-2"
      >
        <p className="m-0 font-mono text-sm whitespace-pre text-text">{expression}</p>
      </section>
      {note ? <p className="m-0 mt-1.5 text-xs text-text-muted">{note}</p> : null}
    </div>
  );
}

/** Screenshot of the built parrotfish web app, switching cleanly between light and dark files. */
export function DocShot({
  ctx,
  name,
  alt,
  caption,
}: {
  ctx: DocRenderContext;
  name: ShotName;
  alt: string;
  caption: ReactNode;
}) {
  const shot = ctx.shots[name];
  return (
    <figure className="my-5">
      <picture data-doc-shot="" data-light={shot.light} data-dark={shot.dark}>
        <source media="(prefers-color-scheme: dark)" srcSet={shot.dark} />
        <img
          src={shot.light}
          width={shot.width}
          height={shot.height}
          alt={alt}
          loading="lazy"
          decoding="async"
          style={{ maxWidth: shot.width }}
          className="block h-auto w-full rounded-panel border border-border bg-surface"
        />
      </picture>
      <figcaption className="mt-2 text-xs text-text-muted">{caption}</figcaption>
    </figure>
  );
}

/** Definition list for parameter references and glossary entries. */
export function DefList({
  items,
}: {
  items: readonly { id?: string; term: ReactNode; detail: ReactNode }[];
}) {
  return (
    <dl className="my-4 divide-y divide-border rounded-panel border border-border bg-surface px-4">
      {items.map((item, idx) => (
        <div
          key={item.id ?? idx}
          id={item.id}
          className="grid gap-1 py-3 sm:grid-cols-[190px_minmax(0,1fr)] sm:gap-x-4 scroll-mt-16"
        >
          <dt className="font-mono text-sm font-semibold text-text">{item.term}</dt>
          <dd className="m-0 text-sm leading-relaxed text-text">{item.detail}</dd>
        </div>
      ))}
    </dl>
  );
}

/** Relative internal link to another documentation page (or anchor). */
export function DocLink({
  ctx,
  slug,
  hash,
  children,
}: {
  ctx: DocRenderContext;
  slug: string;
  hash?: string;
  children: ReactNode;
}) {
  return (
    <a className="underline hover:text-accent-hover" href={ctx.docsHref(slug, hash)}>
      {children}
    </a>
  );
}
