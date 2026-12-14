// A value that follows another after it has stopped changing for `ms` (DESIGN.md, Behaviour:
// "Live, no Apply", redrawn 150 ms after the last change).

import { useEffect, useState } from "react";

/** Live settings redraw this long after the last change. */
export const LIVE_DEBOUNCE_MS = 150;

export function useDebounced<T>(value: T, ms = LIVE_DEBOUNCE_MS): T {
  const [settled, setSettled] = useState(value);
  useEffect(() => {
    if (Object.is(value, settled)) return;
    const timer = setTimeout(() => setSettled(value), ms);
    return () => clearTimeout(timer);
  }, [value, settled, ms]);
  return settled;
}
