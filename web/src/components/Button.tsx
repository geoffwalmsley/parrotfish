// Button (DESIGN.md, Components): an action, with a verb. Primary (the accent; one per view),
// secondary (bordered) or ghost; lg 40px, md 32px, sm 28px; disabled; with an icon.

import type { ButtonHTMLAttributes, ReactNode } from "react";

export type ButtonVariant = "primary" | "secondary" | "ghost";
export type ButtonSize = "lg" | "md" | "sm";

export interface ButtonProps extends ButtonHTMLAttributes<HTMLButtonElement> {
  variant?: ButtonVariant;
  size?: ButtonSize;
  /** An icon before the label (decorative). */
  icon?: ReactNode;
  /** Takes the width of its container. */
  block?: boolean;
}

const VARIANTS: Record<ButtonVariant, string> = {
  primary:
    "border-accent bg-accent text-on-accent enabled:hover:border-accent-hover enabled:hover:bg-accent-hover",
  secondary: "border-border-strong bg-surface text-text enabled:hover:bg-surface-sunken",
  ghost:
    "border-transparent bg-transparent text-text-muted enabled:hover:bg-surface-sunken enabled:hover:text-text",
};

const SIZES: Record<ButtonSize, string> = {
  lg: "h-10 px-[18px] text-[15px]",
  md: "h-8 px-3 text-base",
  sm: "h-7 px-2.5 text-sm",
};

export function Button({
  variant = "secondary",
  size = "md",
  icon,
  block = false,
  type = "button",
  className = "",
  children,
  ...props
}: ButtonProps) {
  return (
    <button
      type={type}
      className={[
        "inline-flex items-center justify-center gap-1.5 whitespace-nowrap rounded-control border font-medium",
        "disabled:cursor-not-allowed disabled:opacity-45",
        VARIANTS[variant],
        SIZES[size],
        block ? "w-full" : "",
        className,
      ].join(" ")}
      {...props}
    >
      {icon}
      {children}
    </button>
  );
}
