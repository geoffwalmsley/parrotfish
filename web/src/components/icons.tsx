// The app's icons: inline SVG in the text colour (currentColor), drawn on the boards
// (docs/design/build_boards.py, ICON and LOGO). Decorative: the control or text beside each one
// carries its meaning.

import type { ReactNode, SVGProps } from "react";

type IconProps = Omit<SVGProps<SVGSVGElement>, "strokeWidth"> & { size?: number };

/** A 16 × 16 line icon in the text colour. */
function SvgIcon({
  size = 16,
  strokeWidth,
  children,
  ...props
}: IconProps & { strokeWidth: number; children: ReactNode }) {
  return (
    <svg
      width={size}
      height={size}
      viewBox="0 0 16 16"
      fill="none"
      stroke="currentColor"
      strokeWidth={strokeWidth}
      aria-hidden="true"
      focusable="false"
      {...props}
    >
      {children}
    </svg>
  );
}

export function LockIcon(props: IconProps) {
  return (
    <SvgIcon strokeWidth={1.6} {...props}>
      <rect x="3" y="7" width="10" height="7" rx="1.5" />
      <path d="M5.5 7V5a2.5 2.5 0 0 1 5 0v2" />
    </SvgIcon>
  );
}

export function MoonIcon(props: IconProps) {
  return (
    <SvgIcon strokeWidth={1.5} {...props}>
      <path d="M13.5 9.5A5.5 5.5 0 0 1 6.5 2.5a5.5 5.5 0 1 0 7 7z" />
    </SvgIcon>
  );
}

export function SunIcon(props: IconProps) {
  return (
    <SvgIcon strokeWidth={1.5} {...props}>
      <circle cx="8" cy="8" r="3" />
      <path d="M8 1.5v1.5M8 13v1.5M1.5 8H3M13 8h1.5M3.4 3.4l1.06 1.06M11.54 11.54l1.06 1.06M3.4 12.6l1.06-1.06M11.54 4.46l1.06-1.06" />
    </SvgIcon>
  );
}

export function CheckIcon(props: IconProps) {
  return (
    <SvgIcon strokeWidth={2} {...props}>
      <path d="M3 8.5l3 3 7-7" />
    </SvgIcon>
  );
}

export function DownloadIcon(props: IconProps) {
  return (
    <SvgIcon strokeWidth={1.6} {...props}>
      <path d="M8 2v8M4.5 6.5L8 10l3.5-3.5M2.5 13.5h11" />
    </SvgIcon>
  );
}

export function WarnIcon(props: IconProps) {
  return (
    <SvgIcon strokeWidth={1.6} {...props}>
      <path d="M8 1.8l6.5 11.5h-13z" />
      <path d="M8 6.2v3.6M8 11.6v.4" />
    </SvgIcon>
  );
}

export function ErrorIcon(props: IconProps) {
  return (
    <SvgIcon strokeWidth={1.6} {...props}>
      <circle cx="8" cy="8" r="6.5" />
      <path d="M8 4.5v4.2M8 10.8v.5" />
    </SvgIcon>
  );
}

export function ChevronDownIcon(props: IconProps) {
  return (
    <SvgIcon strokeWidth={2} {...props}>
      <path d="M3 6l5 5 5-5" />
    </SvgIcon>
  );
}

export function ChevronRightIcon(props: IconProps) {
  return (
    <SvgIcon strokeWidth={2} {...props}>
      <path d="M5 3l5 5-5 5" />
    </SvgIcon>
  );
}

export function CloseIcon(props: IconProps) {
  return (
    <SvgIcon strokeWidth={1.8} {...props}>
      <path d="M3.5 3.5l9 9M12.5 3.5l-9 9" />
    </SvgIcon>
  );
}

export function CopyIcon(props: IconProps) {
  return (
    <SvgIcon strokeWidth={1.5} {...props}>
      <rect x="5" y="5" width="9" height="9" rx="1.5" />
      <path d="M11 5V3.5A1.5 1.5 0 0 0 9.5 2h-6A1.5 1.5 0 0 0 2 3.5v6A1.5 1.5 0 0 0 3.5 11H5" />
    </SvgIcon>
  );
}

/** A file with an arrow up: the drop zone's (24 × 24, drawn at 36px). */
export function UploadIcon({ size = 36, ...props }: IconProps) {
  return (
    <svg
      width={size}
      height={size}
      viewBox="0 0 24 24"
      fill="none"
      stroke="currentColor"
      strokeWidth={1.5}
      aria-hidden="true"
      focusable="false"
      {...props}
    >
      <path d="M14 3H7a2 2 0 0 0-2 2v14a2 2 0 0 0 2 2h10a2 2 0 0 0 2-2V8z" />
      <path d="M14 3v5h5M12 18v-6M9 15l3-3 3 3" />
    </svg>
  );
}

/** The parrotfish mark: a placeholder (DESIGN.md, decision 7), in the accent. */
export function Logo({ size = 22 }: { size?: number }) {
  return (
    <svg width={size} height={size} viewBox="0 0 24 24" aria-hidden="true" focusable="false">
      <path
        d="M2 12c3-5 8-7 13-6 2 .4 4 1.6 5.5 3L23 7v10l-2.5-2c-1.5 1.4-3.5 2.6-5.5 3-5 1-10-1-13-6z"
        fill="var(--color-accent)"
      />
      <circle cx="7" cy="11" r="1.3" fill="var(--color-surface)" />
      <path
        d="M11 8.5c1 2 1 5 0 7M14.5 8c1 2.5 1 5.5 0 8"
        stroke="var(--color-surface)"
        strokeWidth="1.2"
        fill="none"
      />
    </svg>
  );
}
