// DataTable (DESIGN.md, Components; board docs/design/load.html, "File read: check"): the file
// as read, one row per length class and one column per sample, with each sample's total. It
// scrolls in both directions inside its panel, with the header, the mid-lengths and the totals
// kept in view; the heading says which rows and columns are in view. A sample left out stays in
// the table, greyed and marked.

import type { LfqArrays } from "parrotfish-wasm";
import { useCallback, useEffect, useLayoutEffect, useRef, useState } from "react";
import { grouped, plain } from "../app/format";
import { sampleTotals } from "../data/check";

export interface DataTableProps {
  /** The file as read. */
  lfq: LfqArrays;
  /** The samples left out (0-based columns). */
  leftOut: readonly number[];
  /** The scrolling region's height in pixels. */
  height?: number;
}

/** Each row is 26px high (board: `.datatable td { height: 26px }`). */
const ROW = 26;

interface InView {
  rows: [number, number];
  cols: [number, number];
  scrolls: boolean;
}

export function DataTable({ lfq, leftOut, height = 560 }: DataTableProps) {
  const [rows, cols] = lfq.catch.shape;
  const totals = sampleTotals(lfq);
  const scroller = useRef<HTMLElement>(null);
  const [view, setView] = useState<InView>({ rows: [1, rows], cols: [1, cols], scrolls: false });

  // Which rows and columns are in view, from the scroll position: display only.
  const measure = useCallback(() => {
    const el = scroller.current;
    if (!el) return;
    const head = el.querySelector("thead")?.getBoundingClientRect().height ?? ROW;
    const foot = el.querySelector("tfoot")?.getBoundingClientRect().height ?? ROW;
    const visible = el.clientHeight - head - foot;
    const first = Math.min(rows, Math.floor(el.scrollTop / ROW) + 1);
    const last = Math.min(rows, Math.floor((el.scrollTop + visible) / ROW));
    // The header cells wholly in view, right of the sticky first column.
    const box = el.getBoundingClientRect();
    const sticky = el.querySelector("thead th:first-child")?.getBoundingClientRect().width ?? 0;
    const left = box.left + el.clientLeft + sticky;
    const right = box.left + el.clientLeft + el.clientWidth;
    const shown = Array.from(el.querySelectorAll<HTMLElement>("thead th[data-col]")).filter((c) => {
      const r = c.getBoundingClientRect();
      return r.left >= left - 1 && r.right <= right + 1;
    });
    const colFirst = shown.length ? Number(shown[0]?.dataset.col) + 1 : 1;
    const colLast = shown.length ? Number(shown[shown.length - 1]?.dataset.col) + 1 : cols;
    setView({
      rows: [first, Math.max(first, last)],
      cols: [colFirst, colLast],
      scrolls: el.scrollHeight > el.clientHeight + 1 || el.scrollWidth > el.clientWidth + 1,
    });
  }, [rows, cols]);

  useLayoutEffect(measure, [measure]);
  useEffect(() => {
    const el = scroller.current;
    if (!el || typeof ResizeObserver === "undefined") return;
    const observer = new ResizeObserver(measure);
    observer.observe(el);
    return () => observer.disconnect();
  }, [measure]);

  const range = (what: string, [a, b]: [number, number], n: number) =>
    a === 1 && b === n ? `${what} 1–${n}` : `${what} ${a}–${b} of ${n}`;

  return (
    <section
      aria-labelledby="data-table-title"
      className="min-w-0 overflow-hidden rounded-panel border border-border bg-surface"
    >
      <div className="flex items-center justify-between gap-3 border-b border-border px-3 py-2">
        <h2 id="data-table-title" className="text-base font-[650]">
          The file
        </h2>
        <span className="text-xs text-text-muted">
          {range("rows", view.rows, rows)} · {range("columns", view.cols, cols)}
          {view.scrolls ? " · scrolls" : ""}
        </span>
      </div>
      <section
        ref={scroller}
        onScroll={measure}
        // biome-ignore lint/a11y/noNoninteractiveTabindex: a scrolling region must be reachable by keyboard (axe: scrollable-region-focusable).
        tabIndex={0}
        aria-label="The file as read, scrolls"
        className="overflow-auto"
        style={{ maxHeight: height }}
      >
        <table className="w-full border-separate border-spacing-0 text-xs">
          <caption className="sr-only">
            Counts by length class (rows) and sample (columns), as read, with each sample's total
          </caption>
          <thead>
            <tr>
              <th
                scope="col"
                className="sticky top-0 left-0 z-20 h-[26px] whitespace-nowrap border-b border-border bg-surface-sunken px-2 text-right font-mono text-tick font-semibold"
              >
                length
              </th>
              {lfq.dates.map((date, j) => {
                const out = leftOut.includes(j);
                return (
                  <th
                    // biome-ignore lint/suspicious/noArrayIndexKey: a column's place is its identity; dates may repeat.
                    key={j}
                    data-col={j}
                    scope="col"
                    className={`sticky top-0 z-10 h-[26px] whitespace-nowrap border-b border-border bg-surface-sunken px-2 text-right font-mono text-tick font-semibold ${out ? "text-text-muted line-through" : ""}`}
                  >
                    {date}
                    {out ? <span className="sr-only"> (left out)</span> : null}
                  </th>
                );
              })}
            </tr>
          </thead>
          <tbody>
            {Array.from(lfq.midLengths, (mid, i) => (
              // biome-ignore lint/suspicious/noArrayIndexKey: rows are the file's, in its order.
              <tr key={i}>
                <th
                  scope="row"
                  className="sticky left-0 z-[5] h-[26px] whitespace-nowrap border-b border-border bg-surface-sunken px-2 text-right font-semibold"
                >
                  {plain(mid)}
                </th>
                {lfq.dates.map((_, j) => {
                  const v = lfq.catch.data[i * cols + j] as number;
                  const quiet = v === 0 || Number.isNaN(v) || leftOut.includes(j);
                  return (
                    <td
                      // biome-ignore lint/suspicious/noArrayIndexKey: a cell's place is its identity.
                      key={j}
                      className={`h-[26px] whitespace-nowrap border-b border-border px-2 text-right ${quiet ? "text-text-muted" : ""}`}
                    >
                      {grouped(v)}
                    </td>
                  );
                })}
              </tr>
            ))}
          </tbody>
          <tfoot>
            <tr>
              <th
                scope="row"
                className="sticky bottom-0 left-0 z-20 h-[26px] whitespace-nowrap bg-surface-sunken px-2 text-right font-semibold"
              >
                total
              </th>
              {totals.map((t, j) => (
                <td
                  // biome-ignore lint/suspicious/noArrayIndexKey: one total per column.
                  key={j}
                  className={`sticky bottom-0 z-10 h-[26px] whitespace-nowrap bg-surface-sunken px-2 text-right font-semibold ${leftOut.includes(j) ? "text-text-muted" : ""}`}
                >
                  {grouped(t)}
                </td>
              ))}
            </tr>
          </tfoot>
        </table>
      </section>
    </section>
  );
}
