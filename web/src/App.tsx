// The app: the page the URL's hash names (src/app/routes.ts). The workspace needs data: without
// any (a bookmark, a reload, which empties the memory), `#/analysis` shows the load page instead
// and the URL says so.

import { useEffect } from "react";
import { hrefOf, useRoute } from "./app/routes";
import { useAppStore } from "./app/store";
import { LoadPage } from "./pages/LoadPage";
import { WorkspacePage } from "./pages/WorkspacePage";

export function App() {
  const route = useRoute();
  const hasData = useAppStore((state) => state.data !== null);
  const workspace = route === "workspace" && hasData;
  useEffect(() => {
    if (route === "workspace" && !hasData) {
      // Replace, not push: Back should not return to an empty workspace.
      window.history.replaceState(null, "", hrefOf("load"));
    }
  }, [route, hasData]);
  return workspace ? <WorkspacePage /> : <LoadPage />;
}
