// The wide CSV layout in words, on the load page ("The format") and in Help (#85): one text, so
// the two never say different things.

const EXAMPLE = "length,2024-01-15,2024-02-15\n10.5,0,3\n11.5,2,NA";

function Name({ children }: { children: string }) {
  return <span className="font-mono">{children}</span>;
}

/** A small file in the layout. */
export function FormatExample() {
  return (
    <pre className="m-0 overflow-x-auto rounded-control border border-border bg-surface-sunken px-2.5 py-2 font-mono text-[12.5px] leading-normal text-text">
      {EXAMPLE}
    </pre>
  );
}

/** The layout in full. */
export function FormatRules({ id, className = "" }: { id?: string; className?: string }) {
  return (
    <ul id={id} className={`m-0 list-disc space-y-1 pl-5 text-text-muted ${className}`}>
      <li>
        The first line is the header: a label for the length column (any text, such as{" "}
        <Name>length</Name>), then one sampling date per column, as <Name>YYYY-MM-DD</Name>. The
        dates need not be in order.
      </li>
      <li>
        Each further line is one length class: its mid-length, then one count per date. The
        mid-lengths increase down the file.
      </li>
      <li>
        A missing count is an empty cell, <Name>NA</Name> or <Name>NaN</Name>;{" "}
        <Name>lfqRestructure</Name> reads it as 0.
      </li>
      <li>Use a point for decimals (12.5) and no thousands separator.</li>
      <li>
        This is TropFishR's <Name>lfq</Name> data: <Name>midLengths</Name> down the side,{" "}
        <Name>dates</Name> across the top and <Name>catch</Name> in the cells. A file of single
        measurements, one fish per row, can't be read yet.
      </li>
    </ul>
  );
}
