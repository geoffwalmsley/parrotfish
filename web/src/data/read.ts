// Reading a CSV file on the load page: its bytes are hashed (SHA-256, for the exports) and its
// text is read by the WebAssembly package (`LfqData.fromCsv`), so a file is accepted or rejected
// exactly as in Rust and Python, with the same messages. Nothing leaves the tab.

import type { LfqData } from "parrotfish-wasm";
import { type LoadedData, loadedData } from "../app/store";
import { loadParrotfish } from "../wasm/parrotfish";
import type { ReadFailure } from "./fileError";

export type ReadResult = { data: LoadedData } | { failure: ReadFailure };

/** The SHA-256 of bytes as lowercase hex, or `null` without Web Crypto (an insecure origin). */
export async function sha256Hex(bytes: BufferSource): Promise<string | null> {
  if (!globalThis.crypto?.subtle) return null;
  const digest = await crypto.subtle.digest("SHA-256", bytes);
  return Array.from(new Uint8Array(digest), (b) => b.toString(16).padStart(2, "0")).join("");
}

/** Reads CSV bytes in the wide layout with the package. */
export async function readCsvBytes(
  fileName: string,
  bytes: Uint8Array<ArrayBuffer>,
  options: { example?: boolean; unit?: string } = {},
): Promise<ReadResult> {
  // UTF-8, as the format says; a byte order mark is dropped, and bytes that are not UTF-8
  // become U+FFFD, which the reader then reports in its message.
  const text = new TextDecoder("utf-8").decode(bytes);
  let pf: Awaited<ReturnType<typeof loadParrotfish>>;
  try {
    pf = await loadParrotfish();
  } catch (error) {
    return { failure: failure(fileName, error, text) };
  }
  let lfq: LfqData | undefined;
  try {
    lfq = pf.LfqData.fromCsv(text);
    const file = lfq.toArrays();
    const sha256 = await sha256Hex(bytes);
    return {
      data: loadedData({
        fileName,
        file,
        sha256,
        example: options.example ?? false,
        unit: options.unit ?? "cm",
      }),
    };
  } catch (error) {
    return { failure: failure(fileName, error, text) };
  } finally {
    lfq?.free();
  }
}

/** Reads a file the user dropped or chose. */
export async function readFile(file: File, unit?: string): Promise<ReadResult> {
  const bytes = new Uint8Array(await file.arrayBuffer());
  return readCsvBytes(file.name, bytes, { unit });
}

/** Reads one of the example data sets (its CSV text). */
export function readExample(name: string, csv: string, unit?: string): Promise<ReadResult> {
  return readCsvBytes(name, new TextEncoder().encode(csv), { example: true, unit });
}

/** An error as the load page shows it. */
function failure(fileName: string, error: unknown, text: string): ReadFailure {
  const e = error as { name?: string; kind?: string; message?: string; line?: number };
  const fromPackage = error instanceof Error && e.name === "ParrotfishError";
  return {
    fileName,
    kind: fromPackage ? (e.kind ?? null) : null,
    message: error instanceof Error ? error.message : String(error),
    line: fromPackage && typeof e.line === "number" ? e.line : null,
    text,
  };
}
