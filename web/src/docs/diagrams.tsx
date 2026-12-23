// Inline, theme-aware SVG diagrams for the static documentation pages.
// Colours reference DESIGN.md CSS custom properties so every diagram follows light and dark themes.

function pathFromPoints(points: readonly [number, number][]): string {
  return points
    .map(([x, y], index) => `${index === 0 ? "M" : "L"}${x.toFixed(1)},${y.toFixed(1)}`)
    .join(" ");
}

/** Raw counts compared with lfqRestructure scores (positive peaks filled left, negative hollow right). */
export function RestructureDiagram() {
  const bars = [
    { len: 4.5, count: 0, score: -0.4 },
    { len: 5.5, count: 2, score: -0.2 },
    { len: 6.5, count: 7, score: 0.3 },
    { len: 7.5, count: 16, score: 0.9 },
    { len: 8.5, count: 20, score: 1.3 },
    { len: 9.5, count: 12, score: 0.4 },
    { len: 10.5, count: 4, score: -0.6 },
    { len: 11.5, count: 2, score: -0.8 },
    { len: 12.5, count: 5, score: -0.1 },
    { len: 13.5, count: 11, score: 0.7 },
    { len: 14.5, count: 8, score: 0.4 },
    { len: 15.5, count: 2, score: -0.3 },
  ];
  const maxCount = 20;
  const maxScore = 1.3;
  const top = 36;
  const rowH = 16;
  const barH = 11;

  return (
    <figure className="my-5">
      <svg
        role="img"
        aria-labelledby="diagram-restructure-title"
        viewBox="0 0 640 264"
        className="block h-auto w-full rounded-panel border border-border bg-surface"
      >
        <title id="diagram-restructure-title">
          Comparison of raw fish counts and restructured ELEFAN scores for one sample
        </title>

        {/* Left panel: Raw counts */}
        <text
          x="160"
          y="20"
          textAnchor="middle"
          fontSize="12"
          fontWeight="600"
          fill="var(--color-text)"
        >
          Raw counts (catch)
        </text>
        <line
          x1="56"
          y1={top}
          x2="56"
          y2={top + bars.length * rowH}
          stroke="var(--plot-grid)"
          strokeWidth="1"
        />
        <line
          x1="274"
          y1={top}
          x2="274"
          y2={top + bars.length * rowH}
          stroke="var(--color-border-strong)"
          strokeWidth="1.2"
        />
        {bars.map((bar, idx) => {
          const y = top + (bars.length - 1 - idx) * rowH;
          const w = (bar.count / maxCount) * 180;
          return (
            <g key={`c-${bar.len}`}>
              <text x="46" y={y + 9} textAnchor="end" fontSize="10" fill="var(--color-text-muted)">
                {bar.len.toFixed(1)}
              </text>
              {w > 0 ? (
                <rect x={274 - w} y={y + 2} width={w} height={barH} fill="var(--plot-count)" />
              ) : null}
            </g>
          );
        })}
        <text
          x="16"
          y={top + (bars.length * rowH) / 2}
          textAnchor="middle"
          fontSize="10"
          fill="var(--color-text-muted)"
          transform={`rotate(-90 16 ${top + (bars.length * rowH) / 2})`}
        >
          Mid-length (cm)
        </text>
        <text x="165" y="250" textAnchor="middle" fontSize="10" fill="var(--color-text-muted)">
          Young cohort (large peak) and older cohort (smaller peak)
        </text>

        {/* Arrow between panels */}
        <line x1="296" y1="132" x2="334" y2="132" stroke="var(--color-accent)" strokeWidth="2" />
        <polygon points="332,127 342,132 332,137" fill="var(--color-accent)" />
        <text
          x="319"
          y="120"
          textAnchor="middle"
          fontSize="10"
          fontWeight="600"
          fill="var(--color-accent)"
        >
          MA
        </text>

        {/* Right panel: Restructured scores */}
        <text
          x="488"
          y="20"
          textAnchor="middle"
          fontSize="12"
          fontWeight="600"
          fill="var(--color-text)"
        >
          Restructured scores (rcounts)
        </text>
        <rect
          x="362"
          y={top}
          width="126"
          height={bars.length * rowH}
          fill="var(--plot-shade-positive)"
          fillOpacity="0.35"
        />
        <rect
          x="488"
          y={top}
          width="126"
          height={bars.length * rowH}
          fill="var(--plot-shade-negative)"
          fillOpacity="0.35"
        />
        <line
          x1="488"
          y1={top}
          x2="488"
          y2={top + bars.length * rowH}
          stroke="var(--color-border-strong)"
          strokeWidth="1.2"
        />
        {bars.map((bar, idx) => {
          const y = top + (bars.length - 1 - idx) * rowH;
          const w = (Math.abs(bar.score) / maxScore) * 108;
          return bar.score >= 0 ? (
            <rect
              key={`s-${bar.len}`}
              x={488 - w}
              y={y + 2}
              width={w}
              height={barH}
              fill="var(--plot-positive)"
            />
          ) : (
            <rect
              key={`s-${bar.len}`}
              x={488}
              y={y + 2}
              width={w}
              height={barH}
              fill="var(--color-surface)"
              stroke="var(--plot-negative-edge)"
              strokeWidth="1.1"
            />
          );
        })}
        <text x="425" y="250" textAnchor="middle" fontSize="10" fill="var(--color-text-muted)">
          Positive (filled, left)
        </text>
        <text x="551" y="250" textAnchor="middle" fontSize="10" fill="var(--color-text-muted)">
          Negative (hollow, right)
        </text>
      </svg>
      <figcaption className="mt-2 text-xs text-text-muted">
        Schematic example of one sampling date. Comparing each count against its moving average (
        <span className="font-mono">MA</span>) turns both the large young cohort and the smaller
        older cohort into clear positive peaks (filled bars, drawn left of the date as in{" "}
        <span className="font-mono">plot.lfq</span>) separated by negative troughs (hollow bars,
        drawn right).
      </figcaption>
    </figure>
  );
}

/** Standard von Bertalanffy growth curves showing Linf, t0, and three K values. */
export function VbgfDiagram() {
  const Linf = 80;
  const t0 = -0.1;
  const x0 = 60;
  const x1 = 604;
  const y0 = 228;
  const y1 = 26;
  const tMin = -0.2;
  const tMax = 6;
  const lMax = 90;

  const sx = (t: number) => x0 + ((t - tMin) / (tMax - tMin)) * (x1 - x0);
  const sy = (l: number) => y0 - (l / lMax) * (y0 - y1);

  const curve = (K: number): string => {
    const pts: [number, number][] = [];
    for (let i = 0; i <= 80; i++) {
      const t = t0 + (i / 80) * (tMax - t0);
      const l = Linf * (1 - Math.exp(-K * (t - t0)));
      pts.push([sx(t), sy(l)]);
    }
    return pathFromPoints(pts);
  };

  return (
    <figure className="my-5">
      <svg
        role="img"
        aria-labelledby="diagram-vbgf-title"
        viewBox="0 0 640 272"
        className="block h-auto w-full rounded-panel border border-border bg-surface"
      >
        <title id="diagram-vbgf-title">
          Standard von Bertalanffy growth curves with Linf = 80 cm, t0 = -0.1 years, and K = 0.3,
          0.6, and 1.2 per year
        </title>

        {/* Grid lines */}
        {[0, 20, 40, 60, 80].map((l) => (
          <g key={`gl-${l}`}>
            <line
              x1={x0}
              y1={sy(l)}
              x2={x1}
              y2={sy(l)}
              stroke={l === 80 ? "var(--color-accent)" : "var(--plot-grid)"}
              strokeWidth={l === 80 ? "1.3" : "1"}
              strokeDasharray={l === 80 ? "5 4" : undefined}
            />
            <text
              x={x0 - 8}
              y={sy(l) + 4}
              textAnchor="end"
              fontSize="11"
              fill="var(--color-text-muted)"
            >
              {l}
            </text>
          </g>
        ))}
        {[0, 1, 2, 3, 4, 5, 6].map((t) => (
          <g key={`gt-${t}`}>
            <line
              x1={sx(t)}
              y1={y0}
              x2={sx(t)}
              y2={y0 + 5}
              stroke="var(--color-border-strong)"
              strokeWidth="1"
            />
            <text
              x={sx(t)}
              y={y0 + 18}
              textAnchor="middle"
              fontSize="11"
              fill="var(--color-text-muted)"
            >
              {t}
            </text>
          </g>
        ))}

        {/* Frame */}
        <rect
          x={x0}
          y={y1}
          width={x1 - x0}
          height={y0 - y1}
          fill="none"
          stroke="var(--color-border-strong)"
          strokeWidth="1.2"
        />

        {/* Linf label */}
        <text x={x0 + 10} y={sy(80) - 6} fontSize="11" fontWeight="600" fill="var(--color-accent)">
          Linf = 80 cm (asymptotic length)
        </text>

        {/* Curves */}
        <path d={curve(1.2)} fill="none" stroke="var(--plot-curve)" strokeWidth="2.4" />
        <path
          d={curve(0.6)}
          fill="none"
          stroke="var(--plot-best)"
          strokeWidth="2.2"
          strokeDasharray="7 4"
        />
        <path
          d={curve(0.3)}
          fill="none"
          stroke="var(--color-text-muted)"
          strokeWidth="2"
          strokeDasharray="2 4"
        />

        {/* t0 marker */}
        <line
          x1={sx(t0) + 5}
          y1={sy(0) - 2}
          x2={sx(0.42)}
          y2={sy(4.5)}
          stroke="var(--color-border-strong)"
          strokeWidth="1"
        />
        <circle cx={sx(t0)} cy={sy(0)} r="4" fill="var(--color-accent)" />
        <text x={sx(0.45)} y={sy(4)} fontSize="10" fill="var(--color-text)">
          t0 = −0.1
        </text>

        {/* Direct labels */}
        <text x={sx(0.8)} y={sy(72)} fontSize="11" fontWeight="600" fill="var(--plot-curve)">
          K = 1.2 / yr
        </text>
        <text x={sx(1.65)} y={sy(62.5)} fontSize="11" fontWeight="600" fill="var(--plot-best)">
          K = 0.6 / yr
        </text>
        <text x={sx(4.1)} y={sy(48)} fontSize="11" fontWeight="600" fill="var(--color-text-muted)">
          K = 0.3 / yr
        </text>

        {/* Axis labels */}
        <text
          x={(x0 + x1) / 2}
          y="262"
          textAnchor="middle"
          fontSize="12"
          fill="var(--color-text-muted)"
        >
          Age (years)
        </text>
        <text
          x="18"
          y={(y0 + y1) / 2}
          textAnchor="middle"
          fontSize="12"
          fill="var(--color-text-muted)"
          transform={`rotate(-90 18 ${(y0 + y1) / 2})`}
        >
          Length (cm)
        </text>
      </svg>
      <figcaption className="mt-2 text-xs text-text-muted">
        All three curves share <span className="font-mono">Linf = 80 cm</span> and{" "}
        <span className="font-mono">t0 = −0.1</span>. Larger <span className="font-mono">K</span>{" "}
        values reach <span className="font-mono">Linf</span> much sooner: short-lived tropical
        species often sit near <span className="font-mono">K &gt; 1</span>, while slow-growing
        groundfish sit below <span className="font-mono">0.3</span>.
      </figcaption>
    </figure>
  );
}

/** Seasonally oscillating VBGF curves (Somers 1988) showing C = 0, 0.5, and 1.0 with ts = 0.5. */
export function SeasonalVbgfDiagram() {
  const Linf = 80;
  const K = 0.6;
  const t0 = -0.1;
  const ts = 0.5;
  const x0 = 60;
  const x1 = 604;
  const y0 = 228;
  const y1 = 26;
  const tMin = 0;
  const tMax = 3;
  const lMax = 80;

  const sx = (t: number) => x0 + ((t - tMin) / (tMax - tMin)) * (x1 - x0);
  const sy = (l: number) => y0 - (l / lMax) * (y0 - y1);

  const curve = (C: number): string => {
    const pts: [number, number][] = [];
    const s0 = ((C * K) / (2 * Math.PI)) * Math.sin(2 * Math.PI * (t0 - ts));
    for (let i = 0; i <= 120; i++) {
      const t = tMin + (i / 120) * (tMax - tMin);
      const st = ((C * K) / (2 * Math.PI)) * Math.sin(2 * Math.PI * (t - ts));
      const l = Linf * (1 - Math.exp(-(K * (t - t0) + st - s0)));
      pts.push([sx(t), sy(Math.max(0, l))]);
    }
    return pathFromPoints(pts);
  };

  return (
    <figure className="my-5">
      <svg
        role="img"
        aria-labelledby="diagram-seasonal-vbgf-title"
        viewBox="0 0 640 272"
        className="block h-auto w-full rounded-panel border border-border bg-surface"
      >
        <title id="diagram-seasonal-vbgf-title">
          Seasonally oscillating von Bertalanffy growth curves with C = 0, C = 0.5, and C = 1.0 at
          ts = 0.5
        </title>

        {/* Grid */}
        {[0, 20, 40, 60, 80].map((l) => (
          <g key={`sl-${l}`}>
            <line x1={x0} y1={sy(l)} x2={x1} y2={sy(l)} stroke="var(--plot-grid)" strokeWidth="1" />
            <text
              x={x0 - 8}
              y={sy(l) + 4}
              textAnchor="end"
              fontSize="11"
              fill="var(--color-text-muted)"
            >
              {l}
            </text>
          </g>
        ))}

        {/* Summer / Winter guide lines */}
        {[0.5, 1.5, 2.5].map((t) => (
          <line
            key={`ts-${t}`}
            x1={sx(t)}
            y1={y1}
            x2={sx(t)}
            y2={y0}
            stroke="var(--plot-shade-positive)"
            strokeWidth="1.2"
            strokeDasharray="3 3"
          />
        ))}
        {[1, 2].map((t) => (
          <line
            key={`wp-${t}`}
            x1={sx(t)}
            y1={y1}
            x2={sx(t)}
            y2={y0}
            stroke="var(--plot-shade-negative)"
            strokeWidth="1.2"
            strokeDasharray="3 3"
          />
        ))}

        {[0, 0.5, 1, 1.5, 2, 2.5, 3].map((t) => (
          <g key={`st-${t}`}>
            <line
              x1={sx(t)}
              y1={y0}
              x2={sx(t)}
              y2={y0 + 5}
              stroke="var(--color-border-strong)"
              strokeWidth="1"
            />
            <text
              x={sx(t)}
              y={y0 + 18}
              textAnchor="middle"
              fontSize="11"
              fill="var(--color-text-muted)"
            >
              {t}
            </text>
          </g>
        ))}

        <rect
          x={x0}
          y={y1}
          width={x1 - x0}
          height={y0 - y1}
          fill="none"
          stroke="var(--color-border-strong)"
          strokeWidth="1.2"
        />

        {/* Curves */}
        <path
          d={curve(0)}
          fill="none"
          stroke="var(--color-text-muted)"
          strokeWidth="2"
          strokeDasharray="3 4"
        />
        <path
          d={curve(0.5)}
          fill="none"
          stroke="var(--plot-best)"
          strokeWidth="2.2"
          strokeDasharray="8 4"
        />
        <path d={curve(1)} fill="none" stroke="var(--plot-curve)" strokeWidth="2.4" />

        {/* Annotations */}
        <text
          x={sx(0.5)}
          y={y1 + 14}
          textAnchor="middle"
          fontSize="10"
          fill="var(--color-text-muted)"
        >
          ts = 0.5 (fastest)
        </text>
        <text
          x={sx(2.0)}
          y={y1 + 14}
          textAnchor="middle"
          fontSize="10"
          fill="var(--color-text-muted)"
        >
          WP = 2.0 (slowest)
        </text>

        {/* Legend in bottom-right clear area */}
        <rect
          x={x1 - 156}
          y={y0 - 66}
          width="146"
          height="56"
          rx="6"
          fill="var(--color-surface)"
          stroke="var(--color-border)"
          strokeWidth="1"
        />
        <line
          x1={x1 - 146}
          y1={y0 - 50}
          x2={x1 - 122}
          y2={y0 - 50}
          stroke="var(--color-text-muted)"
          strokeWidth="2"
          strokeDasharray="3 4"
        />
        <text
          x={x1 - 115}
          y={y0 - 46}
          fontSize="10.5"
          fontWeight="600"
          fill="var(--color-text-muted)"
        >
          C = 0 (steady)
        </text>
        <line
          x1={x1 - 146}
          y1={y0 - 34}
          x2={x1 - 122}
          y2={y0 - 34}
          stroke="var(--plot-best)"
          strokeWidth="2.2"
          strokeDasharray="8 4"
        />
        <text x={x1 - 115} y={y0 - 30} fontSize="10.5" fontWeight="600" fill="var(--plot-best)">
          C = 0.5
        </text>
        <line
          x1={x1 - 146}
          y1={y0 - 18}
          x2={x1 - 122}
          y2={y0 - 18}
          stroke="var(--plot-curve)"
          strokeWidth="2.4"
        />
        <text x={x1 - 115} y={y0 - 14} fontSize="10.5" fontWeight="600" fill="var(--plot-curve)">
          C = 1.0 (pauses)
        </text>

        <text
          x={(x0 + x1) / 2}
          y="262"
          textAnchor="middle"
          fontSize="12"
          fill="var(--color-text-muted)"
        >
          Age (years)
        </text>
        <text
          x="18"
          y={(y0 + y1) / 2}
          textAnchor="middle"
          fontSize="12"
          fill="var(--color-text-muted)"
          transform={`rotate(-90 18 ${(y0 + y1) / 2})`}
        >
          Length (cm)
        </text>
      </svg>
      <figcaption className="mt-2 text-xs text-text-muted">
        Seasonally oscillating VBGF (<span className="font-mono">Linf = 80</span>,{" "}
        <span className="font-mono">K = 0.6</span>, <span className="font-mono">t0 = −0.1</span>,{" "}
        <span className="font-mono">ts = 0.5</span>). At <span className="font-mono">C = 1</span>,
        growth briefly halts at the winter point (<span className="font-mono">WP = ts + 0.5</span>{" "}
        modulo 1) and speeds up at the summer point (<span className="font-mono">ts</span>).
      </figcaption>
    </figure>
  );
}

/** Schematic Linf × K ridge showing why negatively correlated pairs share similar Rn scores. */
export function RidgeDiagram() {
  const x0 = 64;
  const x1 = 604;
  const y0 = 224;
  const y1 = 26;
  // Constant phi' = log10(K) + 2*log10(Linf) = 3.5 -> K = 10^(3.5) / Linf^2
  const phiTarget = 3.5;
  const lMin = 55;
  const lMax = 115;
  const kMin = 0.15;
  const kMax = 1.2;

  const sx = (l: number) => x0 + ((l - lMin) / (lMax - lMin)) * (x1 - x0);
  const sy = (k: number) =>
    y0 - ((Math.log10(k) - Math.log10(kMin)) / (Math.log10(kMax) - Math.log10(kMin))) * (y0 - y1);

  const isoPath = (phi: number): string => {
    const pts: [number, number][] = [];
    for (let i = 0; i <= 60; i++) {
      const l = lMin + (i / 60) * (lMax - lMin);
      const k = 10 ** (phi - 2 * Math.log10(l));
      if (k >= kMin && k <= kMax) pts.push([sx(l), sy(k)]);
    }
    return pathFromPoints(pts);
  };

  const bestL = 80;
  const bestK = 0.494;
  const altL = 100;
  const altK = 0.316;

  return (
    <figure className="my-5">
      <svg
        role="img"
        aria-labelledby="diagram-ridge-title"
        viewBox="0 0 640 268"
        className="block h-auto w-full rounded-panel border border-border bg-surface"
      >
        <title id="diagram-ridge-title">
          Schematic score surface showing a banana-shaped high-Rn ridge along constant phi prime
          values of Linf and K
        </title>

        {/* Background bands representing score contours */}
        <rect x={x0} y={y1} width={x1 - x0} height={y0 - y1} fill="var(--color-surface-sunken)" />

        {/* Grid ticks */}
        {[60, 70, 80, 90, 100, 110].map((l) => (
          <g key={`rl-${l}`}>
            <line x1={sx(l)} y1={y1} x2={sx(l)} y2={y0} stroke="var(--plot-grid)" strokeWidth="1" />
            <text
              x={sx(l)}
              y={y0 + 18}
              textAnchor="middle"
              fontSize="11"
              fill="var(--color-text-muted)"
            >
              {l}
            </text>
          </g>
        ))}
        {[0.2, 0.3, 0.5, 0.8, 1.0].map((k) => (
          <g key={`rk-${k}`}>
            <line x1={x0} y1={sy(k)} x2={x1} y2={sy(k)} stroke="var(--plot-grid)" strokeWidth="1" />
            <text
              x={x0 - 8}
              y={sy(k) + 4}
              textAnchor="end"
              fontSize="11"
              fill="var(--color-text-muted)"
            >
              {k}
            </text>
          </g>
        ))}

        {/* Wide outer high-score band, tighter inner ridge, constant phi' line */}
        <clipPath id="ridge-clip">
          <rect x={x0} y={y1} width={x1 - x0} height={y0 - y1} />
        </clipPath>
        <g clipPath="url(#ridge-clip)">
          <path
            d={isoPath(phiTarget)}
            fill="none"
            stroke="var(--plot-shade-positive)"
            strokeWidth="54"
            strokeLinecap="round"
            opacity="0.7"
          />
          <path
            d={isoPath(phiTarget)}
            fill="none"
            stroke="var(--color-accent)"
            strokeWidth="20"
            strokeLinecap="round"
            opacity="0.28"
          />
          <path
            d={isoPath(phiTarget)}
            fill="none"
            stroke="var(--color-accent)"
            strokeWidth="2"
            strokeDasharray="6 4"
          />
        </g>

        <rect
          x={x0}
          y={y1}
          width={x1 - x0}
          height={y0 - y1}
          fill="none"
          stroke="var(--color-border-strong)"
          strokeWidth="1.2"
        />

        {/* Two points on the same ridge */}
        <circle
          cx={sx(bestL)}
          cy={sy(bestK)}
          r="6"
          fill="var(--color-surface)"
          stroke="var(--color-text)"
          strokeWidth="2"
        />
        <text
          x={sx(bestL) + 10}
          y={sy(bestK) - 24}
          fontSize="11"
          fontWeight="600"
          fill="var(--color-text)"
        >
          Linf = 80, K = 0.49
        </text>
        <text x={sx(bestL) + 10} y={sy(bestK) - 10} fontSize="10" fill="var(--color-text-muted)">
          Rn ≈ 0.42 (φ′ = 3.50)
        </text>

        <circle
          cx={sx(altL)}
          cy={sy(altK)}
          r="5"
          fill="var(--color-surface)"
          stroke="var(--color-text-muted)"
          strokeWidth="2"
        />
        <text
          x={sx(altL) - 12}
          y={sy(altK) + 22}
          textAnchor="end"
          fontSize="11"
          fill="var(--color-text)"
        >
          Linf = 100, K = 0.32
        </text>
        <text
          x={sx(altL) - 12}
          y={sy(altK) + 35}
          textAnchor="end"
          fontSize="10"
          fill="var(--color-text-muted)"
        >
          Rn ≈ 0.41 (same φ′)
        </text>

        <text x={sx(66)} y={sy(0.86)} fontSize="10" fontWeight="600" fill="var(--color-accent)">
          High-Rn ridge along constant φ′
        </text>

        <text
          x={(x0 + x1) / 2}
          y="258"
          textAnchor="middle"
          fontSize="12"
          fill="var(--color-text-muted)"
        >
          Asymptotic length, Linf (cm)
        </text>
        <text
          x="18"
          y={(y0 + y1) / 2}
          textAnchor="middle"
          fontSize="12"
          fill="var(--color-text-muted)"
          transform={`rotate(-90 18 ${(y0 + y1) / 2})`}
        >
          Growth rate, K (log scale)
        </text>
      </svg>
      <figcaption className="mt-2 text-xs text-text-muted">
        Schematic of the common <span className="font-mono">Linf</span>–
        <span className="font-mono">K</span> trade-off. When old fish are scarce, a lower{" "}
        <span className="font-mono">Linf</span> with faster <span className="font-mono">K</span>{" "}
        fits the observed cohort peaks nearly as well as a higher{" "}
        <span className="font-mono">Linf</span> with slower <span className="font-mono">K</span>,
        producing a diagonal band of similar <span className="font-mono">Rn</span> scores along a
        constant growth performance index (<span className="font-mono">phiL</span>, φ′).
      </figcaption>
    </figure>
  );
}
