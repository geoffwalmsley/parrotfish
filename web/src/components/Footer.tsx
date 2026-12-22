// The footer of Home and of the load page's start (board docs/design/load.html): parrotfish's
// version from the package, the TropFishR commit, and links to the source and to how the results
// match R. `PrivacyNote` is the note above it, in the same words on both pages (DESIGN.md,
// Principle 4).

import { useEffect, useState } from "react";
import tropfishrCommit from "../../../reference/TROPFISHR_COMMIT?raw";
import { loadParrotfish } from "../wasm/parrotfish";
import { LockIcon } from "./icons";

/** The repository, for the links. */
export const REPOSITORY = "https://github.com/geoffwalmsley/parrotfish";

/** The pinned TropFishR commit, as printed: its first seven digits. */
export const TROPFISHR_COMMIT = tropfishrCommit.trim().slice(0, 7);

export function Footer() {
  const [version, setVersion] = useState<string | null>(null);
  useEffect(() => {
    let live = true;
    loadParrotfish()
      .then((pf) => live && setVersion(pf.version()))
      .catch(() => {});
    return () => {
      live = false;
    };
  }, []);
  return (
    <footer className="flex flex-wrap justify-center gap-x-4 gap-y-1 border-t border-border p-4 text-xs text-text-muted">
      <span>parrotfish{version ? ` ${version}` : ""}</span>
      <span>
        TropFishR <span className="font-mono">{TROPFISHR_COMMIT}</span>
      </span>
      <a className="text-text-muted no-underline hover:underline" href="./docs/">
        Documentation
      </a>
      <a className="text-text-muted no-underline hover:underline" href={REPOSITORY}>
        Source and licence (GPL-3)
      </a>
      <a
        className="text-text-muted no-underline hover:underline"
        href={`${REPOSITORY}/blob/main/TECHNICAL.md`}
      >
        How it matches R
      </a>
    </footer>
  );
}

export function PrivacyNote({ className = "" }: { className?: string }) {
  return (
    <div
      className={`flex items-start gap-3 rounded-panel bg-surface-sunken px-3.5 py-3 text-sm ${className}`}
    >
      <LockIcon size={18} className="mt-px flex-none text-success" />
      <p className="m-0">
        <b>Your data stays on this computer.</b> The file is read by this page and never sent
        anywhere: there is no server. Closing the tab discards it.
      </p>
    </div>
  );
}
