// DataCheck (DESIGN.md, Components; board docs/design/load.html, "File read: check"): the
// summary line of the data in use (file, length classes and range, samples and dates, fish) and
// the checks: the steps of the mid-lengths, the dates' order, missing counts, empty samples and
// the smallest sample. A passed check has a tick in the success colour, one worth a look the
// warning triangle; the words say which, so colour is never alone.

import type { ReactNode } from "react";
import type { DataCheck as Check } from "../data/check";
import { formatAsRead, formatCount } from "../data/check";
import { CheckIcon, WarnIcon } from "./icons";

export interface DataCheckProps {
  fileName: string;
  /** The check of the data in use (the samples left out excluded). */
  check: Check;
  /** The samples left out, with their dates. */
  leftOut: { index: number; date: string }[];
  /** Puts a left-out sample back. */
  onPutBack: (index: number) => void;
}

interface Item {
  ok: boolean;
  text: ReactNode;
  key: string;
}

const plural = (n: number, one: string, many: string) =>
  `${formatCount(n)} ${n === 1 ? one : many}`;

function items(check: Check): Item[] {
  const out: Item[] = [];
  if (check.minStep !== null && check.maxStep !== null) {
    out.push(
      check.minStep === check.maxStep
        ? {
            ok: true,
            key: "steps",
            text: `Mid-lengths increase in steps of ${formatAsRead(check.minStep)}`,
          }
        : {
            ok: false,
            key: "steps",
            text: `Mid-lengths increase in uneven steps, ${formatAsRead(check.minStep)} to ${formatAsRead(check.maxStep)}`,
          },
    );
  } else {
    out.push({ ok: true, key: "steps", text: "One length class" });
  }
  if (check.datesInOrder) {
    out.push({ ok: true, key: "dates", text: "Dates in order, none repeated" });
  } else if (check.repeatedDates.length > 0) {
    out.push({
      ok: false,
      key: "dates",
      text: (
        <>
          {check.repeatedDates.length === 1 ? "A date is repeated: " : "Dates repeated: "}
          {check.repeatedDates.map((d, i) => (
            <span key={d}>
              {i > 0 ? ", " : ""}
              <span className="font-mono">{d}</span>
            </span>
          ))}
        </>
      ),
    });
  } else {
    out.push({ ok: false, key: "dates", text: "Dates not in order" });
  }
  out.push(
    check.missingCounts === 0
      ? { ok: true, key: "missing", text: "No missing counts" }
      : {
          ok: false,
          key: "missing",
          text: (
            <>
              {plural(check.missingCounts, "missing count", "missing counts")};{" "}
              <span className="font-mono">lfqRestructure</span> reads them as 0
            </>
          ),
        },
  );
  out.push(
    check.emptySamples.length === 0
      ? { ok: true, key: "empty", text: "No empty samples" }
      : {
          ok: false,
          key: "empty",
          text: plural(check.emptySamples.length, "empty sample", "empty samples"),
        },
  );
  if (check.smallest) {
    out.push({
      ok: true,
      key: "smallest",
      text: (
        <>
          Smallest sample: {formatCount(check.smallest.total)} fish (
          <span className="font-mono">{check.smallest.date}</span>)
        </>
      ),
    });
  }
  return out;
}

export function DataCheck({ fileName, check, leftOut, onPutBack }: DataCheckProps) {
  return (
    <>
      <p className="mt-1.5 text-[15px]">
        <b className="font-mono text-[0.92em]">{fileName}</b> · <b>{formatCount(check.nLengths)}</b>{" "}
        {check.nLengths === 1 ? "length class" : "length classes"}, {formatAsRead(check.minLength)}{" "}
        to {formatAsRead(check.maxLength)} · <b>{formatCount(check.nSamples)}</b>{" "}
        {check.nSamples === 1 ? "sample" : "samples"}
        {check.nSamples > 0 ? (
          <>
            , <span className="font-mono">{check.firstDate}</span> to{" "}
            <span className="font-mono">{check.lastDate}</span>
          </>
        ) : null}
        {leftOut.length > 0 ? ` (${formatCount(leftOut.length)} left out)` : ""} ·{" "}
        <b>{formatCount(check.totalFish)}</b> fish
      </p>
      <ul className="m-0 mt-3 flex list-none flex-wrap gap-x-[22px] gap-y-1.5 p-0 text-sm">
        {items(check).map((item) => (
          <li key={item.key} className="flex items-center gap-1.5">
            {item.ok ? (
              <CheckIcon size={14} className="flex-none text-success" />
            ) : (
              <WarnIcon size={15} className="flex-none text-warning" />
            )}
            <span>
              <span className="sr-only">{item.ok ? "Passed: " : "Worth a look: "}</span>
              {item.text}
            </span>
          </li>
        ))}
        {leftOut.map(({ index, date }) => (
          <li key={`left-${index}`} className="flex items-center gap-1.5">
            <CheckIcon size={14} className="flex-none text-success" />
            <span>
              Left out: sample {index + 1} (<span className="font-mono">{date}</span>), no fish
            </span>
            <button
              type="button"
              onClick={() => onPutBack(index)}
              className="min-h-6 rounded-control px-1 text-sm text-accent underline underline-offset-2 hover:text-accent-hover"
            >
              Put it back
            </button>
          </li>
        ))}
      </ul>
    </>
  );
}
