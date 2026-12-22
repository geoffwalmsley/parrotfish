// The app: the page the URL's hash names (src/app/routes.ts). The workspace needs data: without
// any (a bookmark, a reload, which empties the memory), `#/analysis` shows the load page instead
// and the URL says so.

import { useEffect, useState } from "react";
import { hrefOf, useRoute } from "./app/routes";
import { useAppStore } from "./app/store";
import { LandingPage } from "./pages/LandingPage";
import { LoadPage } from "./pages/LoadPage";
import { WorkspacePage } from "./pages/WorkspacePage";

export function App() {
  const route = useRoute();
  const hasData = useAppStore((state) => state.data !== null);
  // Home's "Load your own data" asks for the drop zone, whatever data is in use.
  const [loadStart, setLoadStart] = useState(false);
  useEffect(() => {
    if (route === "workspace" && !hasData) {
      // Replace, not push: Back should not return to an empty workspace.
      window.history.replaceState(null, "", hrefOf("load"));
    }
  }, [route, hasData]);
  useEffect(() => {
    if (route !== "home") setLoadStart(false);
  }, [route]);
  if (route === "workspace" && hasData) return <WorkspacePage />;
  if (route === "home") return <LandingPage onLoadOwn={() => setLoadStart(true)} />;
  return <LoadPage start={loadStart} />;
}
