// Estimates (DESIGN.md, Components; board docs/design/results.html): a fit's estimates, R's
// names first, `Linf` and `K` leading, by the number rules (`Linf` 2 decimals with its unit, `K`
// 3 and per year, `t_anchor` 3 with its day, `C`, `ts` and `phiL` 2, `Rn` 3). The numbers are the
// package's `GaFit` or `SaFit`; this only formats them.

import type { GaFit } from "parrotfish-wasm";
import type { ReactNode } from "react";
import { dayOfYear, fixed } from "../app/format";

/** The estimates a fit gives (`GaFit` and `SaFit` both have them). */
export type Estimated = Pick<
  GaFit,
  "Linf" | "K" | "tAnchor" | "C" | "ts" | "phiL" | "RnMax" | "seasonalised"
>;

export interface EstimatesProps {
  fit: Estimated;
  unit: string;
  /** The fit's TropFishR function, for the table's caption. */
  method?: string;
}

function Row({
  r,
  label,
  lead = false,
  children,
}: {
  r: string;
  label: string;
  lead?: boolean;
  children: ReactNode;
}) {
  return (
    <tr className="border-b border-border">
      <th scope="row" className="py-2 pr-3 text-left align-top font-normal">
        <span className="block font-mono text-sm font-semibold">{r}</span>
        <span className="block text-xs text-text-muted">{label}</span>
      </th>
      <td className="py-2 text-right align-top">
        <span className={`font-semibold ${lead ? "text-[22px] leading-tight" : "text-lg"}`}>
          {children}
        </span>
      </td>
    </tr>
  );
}

function Unit({ children }: { children: string }) {
  return <span className="ml-1 text-xs font-normal text-text-muted">{children}</span>;
}

export function Estimates({ fit, unit, method = "ELEFAN_GA" }: EstimatesProps) {
  return (
    <table className="mt-2 w-full border-collapse">
      <caption className="sr-only">The estimates of {method}</caption>
      <tbody>
        <Row r="Linf" label="Asymptotic length" lead>
          {fixed(fit.Linf, 2)}
          <Unit>{unit}</Unit>
        </Row>
        <Row r="K" label="Growth rate" lead>
          {fixed(fit.K, 3)}
          <Unit>/ year</Unit>
        </Row>
        <Row r="t_anchor" label="Recruitment peak">
          {fixed(fit.tAnchor, 3)}
          <span className="block text-xs font-normal text-text-muted">
            about {dayOfYear(fit.tAnchor)}
          </span>
        </Row>
        {fit.seasonalised ? (
          <>
            <Row r="C" label="Seasonal amplitude">
              {fixed(fit.C, 2)}
            </Row>
            <Row r="ts" label="Summer point">
              {fixed(fit.ts, 2)}
            </Row>
          </>
        ) : null}
        <Row r="phiL" label="φ′, growth performance">
          {fixed(fit.phiL, 2)}
        </Row>
        <Row r="Rn" label="Score (fit)">
          {fixed(fit.RnMax, 3)}
        </Row>
      </tbody>
    </table>
  );
}
