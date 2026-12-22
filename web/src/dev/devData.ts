// The development server only (import.meta.env.DEV; nothing of this is in the build): opening
// `/?example=synLFQ4#/analysis` puts TropFishR's synLFQ4 (or `alba`, `synLFQ7`) in use as the load
// page's example does (src/data/read.ts, `readExample`) and opens the workspace, which App.tsx
// had sent to `#/load` while the store was still empty; `window.parrotfishDev` gives scripts (the
// pull requests' screenshots) the stores and the theme.

import { useFitStore } from "../app/fit";
import { navigate, routeOf } from "../app/routes";
import { useAppStore } from "../app/store";
import { useWorkspaceStore } from "../app/workspace";
import { EXAMPLES } from "../data/examples";
import { readExample } from "../data/read";
import { chooseTheme } from "../theme/theme";

export async function installDevData(hash: string): Promise<void> {
  (window as unknown as { parrotfishDev: unknown }).parrotfishDev = {
    app: useAppStore,
    workspace: useWorkspaceStore,
    fit: useFitStore,
    chooseTheme,
  };
  const name = new URLSearchParams(window.location.search).get("example");
  const example = EXAMPLES.find((e) => e.name === name);
  if (!example) return;
  const route = routeOf(hash);
  const result = await readExample(example.name, example.csv);
  if (!("data" in result)) return;
  useAppStore.getState().setData(result.data);
  if (route === "workspace") navigate("workspace");
}
