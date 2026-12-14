// The app's components (DESIGN.md, Components), built once and used everywhere. #21 starts the
// folder with AppBar, Button and Badge; each screen ticket adds the ones its board needs (#22:
// DropZone, DataCheck, DataTable, FileError).

export { AppBar, type AppBarProps, PRIVACY_LINE } from "./AppBar";
export { Badge, type BadgeProps, type BadgeTone } from "./Badge";
export { Button, type ButtonProps, type ButtonSize, type ButtonVariant } from "./Button";
export { DataCheck, type DataCheckProps } from "./DataCheck";
export { DataTable, type DataTableProps } from "./DataTable";
export { DropZone, type DropZoneProps, type DropZoneState, useFileDrop } from "./DropZone";
export { FileError, type FileErrorProps, FileWarning, type FileWarningProps } from "./FileError";
export * from "./icons";
