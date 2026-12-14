// The analysis workspace (DESIGN.md, "Layout"; the frame of docs/design/restructure.html): the
// app bar, then three columns that stay put: the settings rail (304px), the plot (the rest, at
// least 640px) and the estimates (320px). Below 1024px they stack, in the same order. #21 builds
// the frame; the rail's sections, the plot and the estimates come with #23 and #24.

import { hrefOf, navigate } from "../app/routes";
import { summarise, useAppStore } from "../app/store";
import { AppBar } from "../components";

export function WorkspacePage() {
  const data = useAppStore((state) => state.data);
  return (
    <>
      <AppBar
        homeHref={hrefOf("load")}
        data={data ? summarise(data) : null}
        onChangeData={() => navigate("load")}
      />
      <div className="grid min-h-[calc(100vh-3rem)] grid-cols-1 content-start lg:content-stretch lg:grid-cols-[304px_minmax(640px,1fr)_320px]">
        <aside
          aria-label="Settings"
          className="border-border bg-surface max-lg:border-b lg:overflow-y-auto lg:border-r"
        />
        <main className="min-w-0 px-5 pt-4 pb-6">
          <h1 className="sr-only">Analysis</h1>
        </main>
        <aside
          aria-labelledby="estimates-title"
          className="border-border bg-surface px-4 pt-4 pb-6 max-lg:border-t lg:border-l"
        >
          <h2 id="estimates-title" className="text-md">
            Estimates
          </h2>
        </aside>
      </div>
    </>
  );
}
