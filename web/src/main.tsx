import { StrictMode } from "react";
import { createRoot } from "react-dom/client";
import { App } from "./App";
import { loadParrotfish } from "./wasm/parrotfish";
import "./index.css";

// Compile the WebAssembly package while the page is read, so the first file loads at once.
void loadParrotfish();

// The development server's example data and hooks (src/dev/devData.ts); not in the build. The
// page asked for is read now: App sends an empty workspace to `#/load` before the example is in.
if (import.meta.env.DEV) {
  const hash = window.location.hash;
  void import("./dev/devData").then((dev) => dev.installDevData(hash));
}

const root = document.getElementById("root");
if (!root) throw new Error("index.html has no #root");
createRoot(root).render(
  <StrictMode>
    <App />
  </StrictMode>,
);
