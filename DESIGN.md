# parrotfish web design language

The design of the web app (`web/`, from #21): what it shows, how, and the rules a change has to
keep, so a design review has something to check against. How the app is built (Vite, React,
TypeScript, Tailwind, Plotly.js, the WebAssembly package in a Web Worker) is in `TECHNICAL.md`
once #21 lands; this file does not repeat it.

**Status: proposal (#20).** Nothing here is built yet. Every rule is a **Target** until the
ticket that builds it lands, and the ticket that does takes the mark away and describes the code
as it is. The board→ticket table ([The boards](#the-boards)) says which ticket meets which part.

## Contents

- [Principles](#principles)
- [Who it is for](#who-it-is-for)
- [The flow and the screens](#the-flow-and-the-screens)
- [The boards](#the-boards)
- [Layout](#layout)
- [Colour](#colour)
- [Typography, names and numbers](#typography-names-and-numbers)
- [Plots](#plots)
- [Components](#components)
- [Behaviour](#behaviour)
- [Accessibility](#accessibility)
- [Rules: Do and Don't](#rules)
- [Targets for later screens](#targets-for-later-screens)
- [Agent prompt guide](#agent-prompt-guide)

## Principles

1. **TropFishR's results, in the browser.** The numbers are R's, bit for bit where
   `TECHNICAL.md` says so, and the screen says how to get them in R: every result shows the
   TropFishR call that reproduces it. The app never computes an assessment result itself: the
   restructured scores, curves, scores and estimates come from the WebAssembly package.
   TypeScript does only display arithmetic (a sample's total in the preview, axis ranges, the
   length of a bar on screen, `t_anchor` as a day of the year).
2. **TropFishR's names.** Settings and results carry R's argument names in mono (`MA`,
   `addl.sqrt`, `Linf`, `K`, `t_anchor`, `C`, `ts`, `phiL`, `Rn`, `popSize`, `low_par`), each with
   a short plain label. The users switch between the app, R and papers; one vocabulary serves
   all three.
3. **Experts first, desktop first.** The users already know ELEFAN. Defaults are TropFishR's,
   every setting is visible, nothing is hidden behind a wizard. Help is there on request, never
   in the way. Screens are designed at 1280–1600px.
4. **Your data stays here.** The data is read in the tab and never leaves it: no server, no
   upload, no analytics, no fonts or scripts from other sites. The app says so on every screen,
   in the same words.
5. **The data is the picture.** The length-frequency plot is the centre of the app and stays in
   view from the first restructure to the export. Neutral surfaces, one accent for actions, and
   colour in the plots only where it carries meaning.
6. **Reproducible by default.** Every run has a seed, reported and exported. Settings export as
   JSON and load back. The same data, settings and seed give the same estimates in the app, in
   Python and in R.
7. **Answer first, detail on request.** A result leads with `Linf` and `K`; the run's record,
   the fitness per generation and the code come after.

## Who it is for

Fisheries scientists who would otherwise use TropFishR in R or FiSAT II: stock assessment
staff at fisheries agencies, researchers, and students and trainees in length-based methods
courses. Many work in a second language, some on slow connections or old laptops, and many
have data they may not share outside their institution. They come with five questions, and
the screens are ordered by them:

1. Was my file read right? (classes, dates, counts, gaps)
2. What do the restructured data look like at this `MA`?
3. Which growth curves fit, and how well (`Rn`)?
4. How sure is the fit? (a second seed, the score surface, later the bootstrap)
5. How do I report it, and repeat it in R?

## The flow and the screens

```
Load ──► Check ──► Restructure ──► Fit ──► Read the estimates ──► Export
 └── Load page ──┘ └──────────────── Analysis workspace ────────────────┘
```

Two pages, no wizard:

- **Load** (`load.html`, #22): a drop zone, a file picker and example data; then the check of
  the file read (summary, checks, a plot of the counts, the table); or the error, with its line.
  "Continue to analysis" opens the workspace.
- **Analysis workspace** (`restructure.html`, `fit.html`, `results.html`; #23, #24): three
  columns that stay put. The **settings rail** on the left holds the steps in the order of the
  work: 1 Data, 2 Restructure, 3 Growth curves, 4 Fit. The **plot** is in the middle. The
  **estimates** are on the right. Its states:
  - *Restructured*: `MA` and `addl.sqrt` set, curves entered by hand or none; the estimates
    column says no fit has run.
  - *Fitting*: the Fit section open, its settings locked; the progress panel under the plot,
    the best curves so far dashed on the plot, the estimates dimmed.
  - *Results*: the fitted curves on the plot, the estimates with the exports and the R code.
  - *Score surface* (Target, `surface.html`): with the ELEFAN method, the middle column shows
    the surface over `Linf` and `K`.

Why a workspace and not steps: experts iterate (another `MA`, another seed, other bounds) and
must see the effect on the plot at once; a wizard makes them walk back. The rail's numbered
sections keep the order visible for those who need it.

## The boards

The boards are static HTML mock-ups in `docs/design/`, each screen in light and dark,
generated by `docs/design/build_boards.py` (Python, standard library only) from the tokens
below and from R's own results in `reference/output/`. Open them in a browser; nothing loads
from the network. Change a board by changing the script and running
`python3 docs/design/build_boards.py`; never edit the HTML by hand.

| Board | Screen and states | Tickets |
| --- | --- | --- |
| `index.html` | The flow, the plot and type specimens, the tokens and their contrast | #20 |
| `load.html` | Load: nothing loaded; a file read, to check; a file that can't be read (and an empty-sample warning) | #22 |
| `restructure.html` | Workspace, restructured, curves entered; the plot's other states (Counts; Heatmap) | #23 (and the workspace frame for #21, #24) |
| `fit.html` | Workspace, fit running; the Fit section's validation; a cancelled fit | #24 |
| `results.html` | Workspace, fit finished: estimates, exports, the R code, this session's runs | #24 |
| `surface.html` | Workspace, ELEFAN's score surface (Target) | Target: ELEFAN in the WebAssembly package |

**What a board fixes, and what it does not.** A board fixes a screen's regions and their order,
its content, density and wording, and the states it shows. Each board lists, at its top, what it
fixes and what is illustrative. It is not the spec for:

- **Data.** File names, run #2 and timings are invented. The plots are R's output for
  TropFishR's example data (synLFQ4, alba), so their shapes are real.
- **Rules decided here.** Accessibility, behaviour and the number formats are this file's.

The boards use this file's token names and values (unlike a design canvas), so a colour on a
board is the token of the same name. **When a board and this file disagree,** this file wins on
rules and tokens, the board on layout and content. A real conflict goes to the maintainer.

## Layout

**Desktop first** at 1280–1600px. Below 1024px the workspace stacks in one column (rail, plot,
estimates) with the same content and order; phones are not designed for but must stay usable.

| Region | Size | Content |
| --- | --- | --- |
| App bar | 48px high | Logo; the data in use (file name in mono, length classes, samples, date range, "Change data"); "Runs in your browser. Nothing is uploaded."; Help; theme |
| Settings rail | 304px | Sections 1 Data, 2 Restructure, 3 Growth curves, 4 Fit. The open section shows its fields; the others fold to a one-line summary (`MA 11 · addl.sqrt off · ASP 113.04`). The rail scrolls on its own |
| Plot | the rest (≥ 640px) | A toolbar (Show: Scores \| Counts; Style: Bars \| Heatmap; Shading; PNG, SVG, Table), the plot, its legend and caption; while fitting and after, the progress panel |
| Estimates | 320px | Empty state; during a fit, the best so far, dimmed; after, the estimates, exports, the R code, this session's runs |

Spacing is on a 4px grid (4, 8, 12, 16, 20, 24). Radii: 6px for controls, 8px for panels,
10px for the drop zone, round for badges. Shadow only on overlays (tooltips, menus, dialogs).
One surface level: no panels inside panels; a section is separated by a hairline and a heading.

## Colour

Tokens are CSS custom properties, defined for light under `:root` (and `[data-theme=light]`)
and for dark under `[data-theme=dark]` and `prefers-color-scheme: dark`; the Tailwind theme
maps them (#21). The theme follows the system until the user picks one with the toggle, which
is remembered in `localStorage` (the only thing the app stores). Components use tokens only:
no hex values, no Tailwind default colours.

| Token | Light | Dark | Role |
| --- | --- | --- | --- |
| `--color-page` | `#f4f6f7` | `#0d1115` | Page background |
| `--color-surface` | `#ffffff` | `#151a20` | Panels, rail, plot background, inputs |
| `--color-surface-sunken` | `#eaeef1` | `#0a0d10` | Table headers, readouts, code, wells |
| `--color-text` | `#141a20` | `#e6eaee` | Text |
| `--color-text-muted` | `#4f5a65` | `#a2acb6` | Hints, captions, axis ticks |
| `--color-border` | `#d6dce1` | `#2a323b` | Hairlines, panel edges |
| `--color-border-strong` | `#7a8591` | `#76818c` | Input and button edges, plot frame (3:1) |
| `--color-accent` | `#0a6670` | `#5fc4c4` | Primary button, selected segment, ticked box, progress, links |
| `--color-accent-hover` | `#084f57` | `#8fd8d6` | Hover on accent |
| `--color-on-accent` | `#ffffff` | `#062224` | Text on accent |
| `--color-accent-soft` | `#e1f1f2` | `#11302f` | Selected segment, running status |
| `--color-focus` | `#1d5fd6` | `#8ab4f8` | Focus ring, hovered bar outline |
| `--color-success` | `#1c7a3e` | `#62c987` | Passed check, finished |
| `--color-success-soft` | `#e6f4ea` | `#10291a` | Its tint |
| `--color-warning` | `#8a5300` | `#e8b04c` | Worth a look, cancelled |
| `--color-warning-soft` | `#fcf1d9` | `#2e2410` | Its tint |
| `--color-danger` | `#b3261e` | `#ff8a80` | Error, invalid setting |
| `--color-danger-soft` | `#fbe9e7` | `#361614` | Its tint |
| `--plot-positive` | `#161b21` | `#e6eaee` | Positive score bar (TropFishR black) |
| `--plot-negative-edge` | `#3b434c` | `#b9c2cb` | Negative score bar edge (hollow bar) |
| `--plot-count` | `#5a6673` | `#99a5b1` | Count bars |
| `--plot-shade-positive` | `#d3dcfb` | `#1f2a52` | Shading behind positive scores (pale blue) |
| `--plot-shade-negative` | `#fbd5d2` | `#45212a` | Shading behind negative scores (pale red) |
| `--plot-curve` | `#c2410c` | `#d65f24` | Growth curves (over a surface halo) |
| `--plot-best` | `#2554a6` | `#8ab4f8` | Best fitness per generation |
| `--plot-mean` | `#6d7884` | `#8d98a4` | Mean fitness per generation |
| `--plot-grid` | `#e3e7eb` | `#232a32` | Grid lines |
| `--plot-div-n3` | `#b2182b` | `#f4a582` | Heatmap scale, most negative |
| `--plot-div-n2` | `#d6604d` | `#b5524a` | Heatmap scale, negative |
| `--plot-div-n1` | `#f4a582` | `#5a2a2e` | Heatmap scale, slightly negative |
| `--plot-div-0` | `#f4f6f7` | `#151a20` | Heatmap scale, zero |
| `--plot-div-p1` | `#92c5de` | `#1f3a5c` | Heatmap scale, slightly positive |
| `--plot-div-p2` | `#4393c3` | `#3d72ad` | Heatmap scale, positive |
| `--plot-div-p3` | `#2166ac` | `#92c5de` | Heatmap scale, most positive |

**Each colour has one job:**

- **Accent** (teal) for actions and the current choice: the primary button, the selected
  segment, a ticked box, the progress bar, links. One primary button per view.
- **Focus** (blue) only for the focus ring and a hovered bar's outline.
- **Status** colours only for status: success for a passed check and a finished fit, warning
  for something worth a look (an empty sample, a cancelled fit), danger for what stops the
  user (a file that can't be read, an invalid setting). Running is accent.
- **Plot colours** (`--plot-*`) only in plots and their legends.
- Hover is a neutral change (the sunken surface, a stronger border), never a colour of its own.

**The plot colours.** Positive scores are filled with `--plot-positive` (TropFishR's black; light
in dark mode) and negative scores are hollow, `--color-surface` with a `--plot-negative-edge`
outline (TropFishR's white with a grey edge): **filled versus hollow carries the sign**, so it
survives colour-blindness, greyscale printing and the dark theme. The shading behind the bars is
TropFishR's pale red (negative) to pale blue (positive), at an opacity proportional to the score;
it is a background cue and carries nothing the bars don't. Growth curves are `--plot-curve`
(orange) over a 5px halo of `--color-surface`, so they stay visible across bars and shading; on
the heatmap, where orange would meet the red cells, curves are `--color-text`. The heatmap's
diverging scale (`--plot-div-*`, seven steps) is symmetric about zero, red for negative and blue
for positive as in TropFishR's shading, and passes through the surface colour in each theme. The
score surface uses viridis in nine steps (`#440154 #472d7b #3b528b #2c728e #21918c #28ae80
#5ec962 #addc30 #fde725`), the same in both themes, instead of TropFishR's `terrain.colors`:
viridis is perceptually even and reads in greyscale and with colour-blindness.

**Contrast**, computed by `build_boards.py` (which fails if a pair falls below its minimum);
WCAG 2.1 AA asks 4.5:1 for text and 3:1 for UI components and graphics:

| Foreground | Background | Needs | Light | Dark | Role |
| --- | --- | --- | --- | --- | --- |
| `--color-text` | `--color-page` | 4.5:1 | 16.17 | 15.67 | Body text |
| `--color-text` | `--color-surface-sunken` | 4.5:1 | 15.02 | 16.11 | Text in table headers and wells |
| `--color-text-muted` | `--color-page` | 4.5:1 | 6.49 | 8.22 | Hints, captions, axis labels |
| `--color-text-muted` | `--color-surface` | 4.5:1 | 7.04 | 7.59 | Hints in panels |
| `--color-text-muted` | `--color-surface-sunken` | 4.5:1 | 6.03 | 8.45 | Muted text in table headers |
| `--color-accent` | `--color-surface` | 4.5:1 | 6.67 | 8.48 | Links, the selected segment's text |
| `--color-accent` | `--color-accent-soft` | 4.5:1 | 5.74 | 6.84 | Links on the selected tint |
| `--color-on-accent` | `--color-accent` | 4.5:1 | 6.67 | 8.07 | Primary button text |
| `--color-on-accent` | `--color-accent-hover` | 4.5:1 | 9.27 | 10.27 | Primary button text, hovered |
| `--color-border-strong` | `--color-surface` | 3:1 | 3.76 | 4.41 | Input and button edges |
| `--color-focus` | `--color-page` | 3:1 | 5.29 | 8.99 | Focus ring |
| `--color-focus` | `--color-surface` | 3:1 | 5.74 | 8.30 | Focus ring on panels |
| `--color-success` | `--color-success-soft` | 4.5:1 | 4.74 | 7.55 | Passed check |
| `--color-warning` | `--color-warning-soft` | 4.5:1 | 5.64 | 7.81 | Warning |
| `--color-danger` | `--color-danger-soft` | 4.5:1 | 5.58 | 7.18 | Error |
| `--color-danger` | `--color-surface` | 4.5:1 | 6.54 | 7.66 | Field error text |
| `--color-text` | `--color-danger-soft` | 4.5:1 | 14.95 | 13.55 | Text in an error box |
| `--color-text` | `--color-warning-soft` | 4.5:1 | 15.62 | 12.62 | Text in a warning box |
| `--color-text` | `--color-accent-soft` | 4.5:1 | 15.08 | 11.67 | Text in the running status |
| `--plot-positive` | `--plot-shade-positive` | 3:1 | 12.70 | 11.49 | Positive bar on its shading |
| `--plot-negative-edge` | `--plot-shade-negative` | 3:1 | 7.43 | 7.74 | Negative bar's edge on its shading |
| `--plot-negative-edge` | `--color-surface` | 3:1 | 10.03 | 9.70 | Negative bar's edge |
| `--plot-count` | `--color-surface` | 3:1 | 5.86 | 6.97 | Count bar |
| `--plot-curve` | `--color-surface` | 3:1 | 5.18 | 4.60 | Growth curve |
| `--plot-curve` | `--plot-positive` | 3:1 | 3.34 | 3.15 | Growth curve across a positive bar |
| `--plot-curve` | `--plot-shade-positive` | 3:1 | 3.80 | 3.65 | Growth curve on positive shading |
| `--plot-curve` | `--plot-shade-negative` | 3:1 | 3.83 | 3.67 | Growth curve on negative shading |
| `--plot-best` | `--color-surface` | 3:1 | 7.25 | 8.30 | Best fitness line |
| `--plot-mean` | `--color-surface` | 3:1 | 4.50 | 5.96 | Mean fitness line |

The growth curve against a positive bar is the tightest pair (3.15:1 in dark): the halo is part
of the curve, not decoration.

## Typography, names and numbers

**Fonts:** the system UI stack (`system-ui, -apple-system, "Segoe UI", Roboto, "Noto Sans",
sans-serif`) and the system mono stack (`ui-monospace, "SF Mono", Menlo, Consolas, "Liberation
Mono", monospace`). No web fonts: nothing loads from another site, and every script the system
supports works.

| Token | Size | Weight | Role |
| --- | --- | --- | --- |
| `--text-2xl` | 24px | 650 | Page title (h1) on the load page |
| `--text-xl` | 20px | 650 | The workspace's view title ("Restructured data") |
| `--text-lg` | 18px | 600 | Estimate values; `Linf` and `K` at 22px |
| `--text-md` | 16px | 650 | Panel titles ("Estimates"), lead text |
| `--text-base` | 14px | 400/500 | Body, controls |
| `--text-sm` | 13px | 400/600 | Rail labels and fields, captions in panels |
| `--text-xs` | 12px | 400/600 | Table cells, hints, legends, group labels (uppercase, 0.05em) |
| plot ticks | 11px | 400 | Axis tick labels |

Line height 1.5 for text, 1.25 for headings. Headings never skip a level.

**Names.** R's names are in mono, as written in R: `Linf`, `K`, `t_anchor`, `C`, `ts`, `phiL`,
`Rn`, `MA`, `addl.sqrt`, `ASP`, `low_par`, `up_par`, `popSize`, `maxiter`, `run`, `pmutation`,
`pcrossover`, `elitism`, `seed`, `seasonalised`, and the function names (`lfqRestructure`,
`lfqFitCurves`, `ELEFAN_GA`). A plain label goes under or beside each ("Asymptotic length").
Where a typographic symbol helps (φ′ for `phiL`) it goes in the plain label, never instead of
R's name.

**Numbers** (on screen; exports have every digit, see [Behaviour](#behaviour)):

- Tabular figures (`font-variant-numeric: tabular-nums`) everywhere a number is shown.
- `Linf` 2 decimals with its unit (`75.54 cm`); `K` 3 decimals, `/ year` (`0.589`); `t_anchor`
  3 decimals and the day it falls on (`0.284`, "about 15 Apr"); `C`, `ts` and `phiL` 2
  decimals; `Rn` 3 decimals (4 in the progress panel, where it moves in the third); `ASP` 2.
  Settings show what the user typed.
- U+2212 for minus (`−0.492`), and a sign on scores in tooltips (`+1.713`).
- Counts grouped with a comma (`84,819`); dates `YYYY-MM-DD` in mono, as in the files; months
  on axes as `Jan`, with the year under January.
- Lengths in the unit the user chose on the load page (cm by default, mm, or another word); the
  unit is a label only and is never converted.

## Plots

### TropFishR's plots, and what parrotfish draws

| TropFishR | parrotfish | Where | Ticket |
| --- | --- | --- | --- |
| `plot.lfq(lfq, Fname = "catch")`: bars per sample | The same bars, no shading, `--plot-count` | Load (check) and Show: Counts | #22, #23 |
| `plot.lfq(lfq, Fname = "rcounts")`: bars per sample, positive black and negative white, over a red–blue `image()` of the scores | The same: positive filled and to the left of the date, negative hollow and to the right, the longest bar half the shortest gap between samples (`hist.sc = 0.5`), over the shading | Workspace, the default view | #23 |
| (none; the brief's alternative) | Heatmap: one cell per sample and length class, the diverging scale, a colour bar | Style: Heatmap | #23 |
| `lfqFitCurves(..., draw = TRUE)`: dashed black cohort curves | Solid `--plot-curve` curves over a halo; dashed while a fit runs (best so far) | On the plot | #23, #24 |
| `GA::plot(fit)` (`plot.score = TRUE`): best, mean and median fitness per generation | Best (solid, points) and mean (dashed) per generation, live | Progress panel | #24 |
| `ELEFAN`'s `image()` of the score over `Linf` × `K`, with `terrain.colors` | Viridis heatmap, `K` on a log axis, the best cell marked ✕, click a cell to draw its curves | Score surface | Target |
| `ELEFAN`'s K-scan (with `Linf_fix`): `Rn` over `K` | A line, `K` on a log axis | Score surface | Target |
| `ELEFAN_SA`'s score per evaluation | As the GA's progress, best and current per evaluation | Progress panel | Target (#13) |
| `plotBoot`, `LinfK_scatterhist`: bootstrap densities | `Linf` × `K` scatter with marginal densities, the maximum-density estimate and the 95% interval | Results | Target (#30) |
| `plot.catchCurve` | Catch curve with the selected points and the regression line | Mortality | Target (#29) |

### The Plotly theme

One theme object, built at render time from the tokens (`getComputedStyle` on the document) and
rebuilt when the theme changes:

```ts
const layout: Partial<Plotly.Layout> = {
  font: { family: "system-ui, -apple-system, 'Segoe UI', Roboto, 'Noto Sans', sans-serif",
          size: 12, color: t("--color-text") },
  paper_bgcolor: t("--color-surface"),
  plot_bgcolor: t("--color-surface"),
  margin: { l: 52, r: 14, t: 10, b: 46 },
  showlegend: false,                       // the legend is HTML, under the plot
  xaxis: { showgrid: false, zeroline: false, mirror: true, showline: true,
           linecolor: t("--color-border-strong"), ticks: "outside",
           tickcolor: t("--color-border-strong"),
           tickfont: { size: 11, color: t("--color-text-muted") } },
  yaxis: { gridcolor: t("--plot-grid"), zeroline: false, mirror: true, showline: true,
           linecolor: t("--color-border-strong"),
           tickfont: { size: 11, color: t("--color-text-muted") },
           title: { text: "Length (cm)", font: { size: 12, color: t("--color-text-muted") } } },
  hoverlabel: { bgcolor: t("--color-surface"), bordercolor: t("--color-border-strong"),
                font: { size: 12, color: t("--color-text") } },
};
const config: Partial<Plotly.Config> = {
  displayModeBar: false, displaylogo: false, responsive: true, scrollZoom: false,
};
```

- **Bundle:** a partial bundle of `plotly.js/lib/core` with `bar`, `heatmap` and `scatter`
  only (#21).
- **The bars:** one `bar` trace, `orientation: "h"`, on a numeric time axis
  (`lfq.yearDecimals()`): `y` the mid-lengths, `base` the sample's position, `x` the bar's signed
  length, `width` the class width, `marker.color` per bar (`--plot-positive`, or
  `--color-surface` for negative scores) and `marker.line` (`--plot-negative-edge`, 0.8px). The
  x axis gets `tickvals` at the first of each month and `ticktext` as months, with the years
  under January (TropFishR's `date.axis = "traditional"`). A thin `--color-border-strong` line
  marks each sample's date.
- **The shading:** a `heatmap` trace under the bars, `zmid: 0`, colour scale from
  `--plot-shade-negative` through `--color-surface` to `--plot-shade-positive`, no colour bar,
  `hoverinfo: "skip"`.
- **Curves:** per cohort, a `scatter` line of `--color-surface` at 5px, then the curve in
  `--plot-curve` at 2.2px (dashed `6 4` for the best so far). Their points come from
  `lfqFitCurves` in the package (#18), never from a VBGF in TypeScript.
- **Hover:** the bar or cell under the pointer is outlined in `--color-focus`; the tooltip
  shows the date, length, count and score (`customdata`, `hovertemplate`).
- **Export:** PNG (2×) and SVG with `Plotly.downloadImage`, in the current theme, named
  `parrotfish-<data>-<view>.<ext>`; the "Table" button shows the plotted matrix as a table and
  offers its CSV.

### Rules for every plot

- Axes with titles and units on every plot that is read; months and years on time axes.
- A legend in HTML under the plot, and a caption that says what the plot is in TropFishR's
  terms (`lfqRestructure`, `MA 11`).
- A text summary for screen readers (the plot's `aria-label`: what, how many, the curves'
  parameters) and the table view, so the data is reachable without the picture.
- No 3D, no animation beyond the live fitness line, no zoom by scrolling.

## Components

Built once in `web/src/components/`, used everywhere (#21 sets up the folder).

| Component | Purpose | Variants and states |
| --- | --- | --- |
| `AppBar` | Logo, the data in use, the privacy line, Help, theme | without data (load page) |
| `Button` | An action, with a verb | primary (accent), secondary (bordered), ghost; lg 40px, md 32px, sm 28px; disabled; with icon |
| `Segmented` | A choice of two to four views (Scores \| Counts) | `aria-pressed` on the current |
| `Checkbox` | A setting that is on or off (`addl.sqrt`, `seasonalised`, Shading) | on, off, disabled |
| `RField` | A setting: R's name in mono, a plain label, the input, its unit, a hint, an error | number, select, read-only while fitting, invalid |
| `OddStepper` | `MA`: − and + by 2, odd only, at least 1 | — |
| `BoundsTable` | `low_par` and `up_par` per parameter, TropFishR's defaults filled in, "Reset" | invalid pair |
| `RailSection` | A numbered step of the rail; folds to a one-line summary | open, folded, done |
| `Readout` | One computed value in the rail (`ASP`, `Rn` of the entered curves) | — |
| `LfqPlot` | `plot.lfq` and the heatmap, with curves, hover and export | scores, counts; bars, heatmap; shading; curves entered, best so far, fitted |
| `FitProgress` | Generation *g* of `maxiter`, a progress bar, best and mean `Rn`, the `run` counter, the seed, the fitness chart, Cancel | running, finished, cancelled, failed |
| `Estimates` | The estimates table, R's names first | empty, provisional (dimmed), final; seasonal or not |
| `ExportPanel` | CSV (primary), JSON, SVG; the R and Python code with Copy | — |
| `RunList` | This session's runs: seed, `Rn`, `Linf`, `K`; select to view | (open question 4) |
| `DropZone` | Drop or choose a CSV; the format | idle, dragging over, reading |
| `DataCheck` | Summary line and checks (passed, warnings) | — |
| `DataTable` | The file as read, sticky header and first column, totals | scrolls in both directions |
| `FileError` | The core's message verbatim, the app's help, the file's lines around it with the cell marked | error, warning with an action |
| `Badge` | A state in words (Running, Finished, Cancelled) | success, warning, danger, accent, neutral |
| `Tooltip` | Hover details on plots | — |

## Behaviour

- **Live, no Apply.** Changing `MA`, `addl.sqrt` or an entered curve recomputes in the worker
  and redraws the plot (debounced 150ms); `Rn` of the entered curves updates beside them.
- **The fit runs in the Web Worker** (#18). Its progress message per generation carries the
  generation, best and mean fitness, the `run` count and the best solution, so the plot can
  draw the best curves so far. The screen redraws at most once a frame; the fitness chart grows
  point by point. Settings are locked (read-only, still readable) while it runs; Cancel is the
  only action. Cancelling at generation *g* gives exactly the run with `maxiter = g`, so a
  cancelled run can be kept.
- **The seed.** Empty means a new seed, drawn by the package (`crypto.getRandomValues`) and shown
  with the result. "Run again" keeps the seed (same result); clearing it draws a new one.
- **Errors.** The message is the core's, verbatim (`CSV line 1: '15/01/2024' is not a date in
  the form YYYY-MM-DD`): the same text as in Rust and Python. The app adds one or two sentences
  of help for the common cases and the lines of the file around the error. A setting the GA would
  reject is marked at the field before the run; the Run button is disabled and says how many to
  fix. A problem that would stop a later step (an empty sample stops `lfqRestructure`) is a
  warning on the check screen with a way on ("Leave out 2024-04-03"), recorded in the exports.
- **Exports.** "Estimates and settings (CSV)", the primary export: one row per estimate and
  setting, with the seed, the data file's name and its SHA-256, the parrotfish version and the
  TropFishR commit. "Settings (JSON)": the settings alone, which load back. "Plot (SVG)", and PNG
  from the plot's toolbar. Numbers in exports have every digit (the shortest text that reads back
  as the same double) and an ASCII minus.
- **Run it in R.** The TropFishR call that gives the same estimates, with the data set or a
  `read.csv` of the file, copyable; Python likewise (`parrotfish.elefan.fit_ga`).
- **Privacy.** The data lives in memory only. Nothing is written to storage but the theme. No
  network requests after the page has loaded.

## Accessibility

The baseline is **WCAG 2.1 AA**, checked in light and dark:

- **Contrast:** the token pairs above (4.5:1 text, 3:1 UI and graphics), computed and checked by
  `build_boards.py`; #21 moves the check into the web app's tests.
- **Not colour alone:** the sign of a score is filled versus hollow; status is a word (badge) as
  well as a colour; an invalid field has an icon and a message.
- **Keyboard:** every control is reachable and works with the keyboard, in the order of the rail;
  a visible focus ring (`--color-focus`, 2px, offset 2px); Escape cancels a running fit after a
  confirmation and closes menus; no keyboard traps.
- **Plots:** each has an `aria-label` summary, the table view and a CSV, since Plotly's plots are
  not keyboard-accessible.
- **Progress:** an `aria-live="polite"` region announces the fit every 10 generations and at the
  end, not every generation.
- **Forms:** every input has a visible label (R's name and the plain one), errors are tied to
  their field (`aria-describedby`) and announced.
- **Motion:** none needed; under `prefers-reduced-motion` the live fitness line draws without
  transitions.
- **Zoom and reflow:** usable at 200% zoom; below 1024px the workspace stacks without horizontal
  page scroll (the data table and plots scroll inside their own regions).
- **Targets:** controls at least 24 × 24px (WCAG 2.2's 2.5.8, adopted early).
- **Tests (#21):** axe on every screen in both themes, in the Vitest browser run.

## Rules

### Do

- **One primary action per view**, with a verb: "Choose a file", "Continue to analysis",
  "Run ELEFAN_GA", "Estimates and settings (CSV)".
- **Show R's name with every setting and result**, in mono, with the plain label.
- **Show TropFishR's defaults** in the fields, and say where a default comes from ("`Linf` 0.5 to
  1.5 × the largest mid-length").
- **Keep the plot in view** while the user changes settings and while a fit runs.
- **Report the seed** with every result and in every export.
- **Quote the core's error message verbatim**, then help in the app's words.
- **Say what is provisional:** the best so far is dashed on the plot and dimmed in the estimates.
- **Write short, plain sentences.** One idea each; a verb on every button; assume the reader works
  in a second language.

### Don't

- **Don't compute assessment results in TypeScript** (scores, curves, estimates, `phiL`): call
  the package, so the numbers stay R's.
- **Don't rename TropFishR's arguments** or translate them into new jargon; don't drop the R name
  for a symbol.
- **Don't send anything over the network**, load fonts or scripts from other sites, or store the
  data.
- **Don't use colour alone** for the sign of a score, a status or an error.
- **Don't nest panels**; separate sections with space, a hairline and a heading.
- **Don't add a wizard** or hide settings behind "Advanced" when they are TropFishR arguments;
  fold them into a section with a summary line instead.
- **Don't round in exports**, and don't show more digits on screen than the rules above.
- **Don't fix a TropFishR quirk in the display** (bars left of the date for positive scores is
  R's; keep it).

## Targets for later screens

The screens beyond #22–#24, for the tickets that will bring them. Each needs its function in the
WebAssembly package first.

| Screen | Where it goes | Needs |
| --- | --- | --- |
| Score surface and K-scan (`surface.html`) | Fit, method "ELEFAN"; the middle column shows the surface | `ELEFAN` (#12) in the WebAssembly package (a new ticket under #3) |
| ELEFAN_SA | Fit, method "ELEFAN_SA"; its settings in the Fit section; progress per evaluation | #13, then the binding |
| Individual measurements | Load: the long layout (`date,length,frequency`) is recognised, and asks for `bin_size` and `Lmin` before the check | `lfqCreate` (#26) in the package |
| Modify the data | Rail, section 1: re-bin (`bin_size`), a plus group, dates and lengths to keep; the check summary updates | `lfqModify` (#27) in the package |
| Natural mortality | Results: `M` from `M_empirical` with the fitted `Linf` and `K` and a temperature, method named | `M_empirical` (#28) in the package |
| Catch curve | A Mortality view after the fit: the catch curve, the points used, `Z` and its interval | `catchCurve` (#29) |
| Bootstrap | Results: `Linf` × `K` with marginal densities, the estimate and 95% interval; a long run with progress and cancel | `ELEFAN_GA_boot` (#30) |
| Compare runs | Overlay two runs' curves; the session list | open question 4 |

## Agent prompt guide

- Work on a web ticket with the `build-to-design` skill: read the ticket's Design section, this
  file and the boards it names before building, and compare the result with the boards, in light
  and dark, before the pull request.
- Boards fix layout, content, order, wording and states; this file fixes rules and tokens. Don't
  pick a side silently when they disagree: ask.
- Tokens only; a new colour gets a light and a dark value, goes into `build_boards.py`'s
  `TOKENS` and its contrast pairs, and into the Tailwind theme.
- Every assessment number comes from the WebAssembly package; TypeScript formats it by the
  rules in [Typography, names and numbers](#typography-names-and-numbers).
- R's names in mono with plain labels; TropFishR's defaults in the fields.
- Plots through the one Plotly theme; each with a legend, a caption, an `aria-label`, the table
  view and its exports.
- One primary action per view; the plot stays in view; the seed with every result.
- No network requests, no stored data; the privacy line on every screen.
- When a Target here is met, take its mark away in the same pull request and describe the code
  as it now is.
