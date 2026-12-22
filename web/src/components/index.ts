// The app's components (DESIGN.md, Components), built once and used everywhere. #21 started the
// folder with AppBar, Button and Badge; each screen ticket adds the ones its board needs (#22:
// DropZone, DataCheck, DataTable, FileError; #23: the rail's and the plot's; #24: the fit's; #108: GridTable and SurfacePlot).

export { AppBar, type AppBarProps, PRIVACY_LINE } from "./AppBar";
export { Badge, type BadgeProps, type BadgeTone } from "./Badge";
export { type BoundsRow, BoundsTable, type BoundsTableProps } from "./BoundsTable";
export { Button, type ButtonProps, type ButtonSize, type ButtonVariant } from "./Button";
export { Checkbox, type CheckboxProps } from "./Checkbox";
export { DataCheck, type DataCheckProps } from "./DataCheck";
export { DataTable, type DataTableProps } from "./DataTable";
export { DropZone, type DropZoneProps, type DropZoneState, useFileDrop } from "./DropZone";
export { Estimates, type EstimatesProps } from "./Estimates";
export { ExportPanel, type ExportPanelProps } from "./ExportPanel";
export { FileError, type FileErrorProps, FileWarning, type FileWarningProps } from "./FileError";
export { FitProgress, type FitProgressProps, type FitProgressState } from "./FitProgress";
export { Footer, PrivacyNote, REPOSITORY, TROPFISHR_COMMIT } from "./Footer";
export { FormatExample, FormatRules } from "./FormatNotes";
export { type GridRow, GridTable, type GridTableProps } from "./GridTable";
export { HelpPanel } from "./HelpPanel";
export * from "./icons";
export { downloadPlot, LfqPlot, type LfqPlotProps } from "./LfqPlot";
export { OddStepper, type OddStepperProps, stepOdd } from "./OddStepper";
export { RailSection, type RailSectionProps } from "./RailSection";
export { Readout, type ReadoutProps } from "./Readout";
export { RField, type RFieldProps } from "./RField";
export { RunList, type RunListProps } from "./RunList";
export { Segmented, type SegmentedOption, type SegmentedProps } from "./Segmented";
export { SurfacePlot, type SurfacePlotProps } from "./SurfacePlot";
