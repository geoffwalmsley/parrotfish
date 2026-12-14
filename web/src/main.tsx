import { StrictMode } from "react";
import { createRoot } from "react-dom/client";
import { App } from "./App";
import { loadParrotfish } from "./wasm/parrotfish";
import "./index.css";

// Compile the WebAssembly package while the page is read, so the first file loads at once.
void loadParrotfish();

const root = document.getElementById("root");
if (!root) throw new Error("index.html has no #root");
createRoot(root).render(
  <StrictMode>
    <App />
  </StrictMode>,
);
