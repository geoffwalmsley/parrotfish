// The app: the page the URL's hash names (src/app/routes.ts).

import { useRoute } from "./app/routes";
import { LoadPage } from "./pages/LoadPage";
import { WorkspacePage } from "./pages/WorkspacePage";

export function App() {
  const route = useRoute();
  return route === "workspace" ? <WorkspacePage /> : <LoadPage />;
}
