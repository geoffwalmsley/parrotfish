// DropZone (DESIGN.md, Components; board docs/design/load.html, "Nothing loaded"): drop a CSV
// file or choose one. Idle, dragging over, reading. The page listens for the drop
// (`useFileDrop`), so a file dropped anywhere on the load page is read, and the zone shows it.

import { type DragEvent, useCallback, useRef, useState } from "react";
import { Button } from "./Button";
import { UploadIcon } from "./icons";

export type DropZoneState = "idle" | "dragging" | "reading";

export interface DropZoneProps {
  state: DropZoneState;
  /** The file being read, while `state` is `"reading"`. */
  readingName?: string;
  /** Opens the file picker. */
  onChoose: () => void;
}

export function DropZone({ state, readingName, onChoose }: DropZoneProps) {
  const frame =
    state === "dragging" ? "border-accent bg-accent-soft" : "border-border-strong bg-surface";
  return (
    <div
      className={`grid justify-items-center gap-2 rounded-drop border-2 border-dashed px-6 py-9 text-center ${frame}`}
    >
      <UploadIcon className="text-accent" />
      <span className="text-lg" aria-live="polite">
        {state === "reading"
          ? `Reading ${readingName ?? "the file"}…`
          : state === "dragging"
            ? "Drop the file to read it"
            : "Drop a CSV file here"}
      </span>
      <span className="text-text-muted">or</span>
      <Button variant="primary" size="lg" onClick={onChoose} disabled={state === "reading"}>
        Choose a file
      </Button>
      <span className="mt-1.5 text-sm text-text-muted">
        Wide layout: a length column, then one column per sampling date.
      </span>
    </div>
  );
}

/** Whether a drag carries files (not text or a link). */
function hasFiles(event: DragEvent): boolean {
  return Array.from(event.dataTransfer?.types ?? []).includes("Files");
}

/**
 * Listens for a file dragged over an element and dropped on it: `dragging` while one is over
 * it, and `onFile` with the first file dropped.
 */
export function useFileDrop(onFile: (file: File) => void) {
  const [dragging, setDragging] = useState(false);
  // dragenter and dragleave fire for every child crossed: count them.
  const depth = useRef(0);
  const onDragEnter = useCallback((event: DragEvent) => {
    if (!hasFiles(event)) return;
    event.preventDefault();
    depth.current += 1;
    setDragging(true);
  }, []);
  const onDragOver = useCallback((event: DragEvent) => {
    if (!hasFiles(event)) return;
    event.preventDefault();
    event.dataTransfer.dropEffect = "copy";
  }, []);
  const onDragLeave = useCallback((event: DragEvent) => {
    if (!hasFiles(event)) return;
    depth.current = Math.max(0, depth.current - 1);
    if (depth.current === 0) setDragging(false);
  }, []);
  const onDrop = useCallback(
    (event: DragEvent) => {
      if (!hasFiles(event)) return;
      event.preventDefault();
      depth.current = 0;
      setDragging(false);
      const file = event.dataTransfer.files[0];
      if (file) onFile(file);
    },
    [onFile],
  );
  return { dragging, handlers: { onDragEnter, onDragOver, onDragLeave, onDrop } };
}
