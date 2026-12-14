// The load page (DESIGN.md, "The flow and the screens"; board docs/design/load.html). #21 gives
// it its frame: the app bar without data, the title and the lead. The drop zone, the examples,
// the check of the file read and "Continue to analysis" come with #22.

import { hrefOf } from "../app/routes";
import { AppBar } from "../components";

export function LoadPage() {
  return (
    <>
      <AppBar homeHref={hrefOf("load")} />
      <main className="mx-auto max-w-[1120px] px-6 pt-10 pb-8">
        <h1 className="text-2xl" style={{ letterSpacing: "-0.01em" }}>
          Length-frequency analysis, in your browser
        </h1>
        <p className="mt-1.5 max-w-[44rem] text-md font-normal text-text-muted">
          TropFishR's ELEFAN, ported to Rust and run in this tab. Load length-frequency data to
          start.
        </p>
      </main>
    </>
  );
}
