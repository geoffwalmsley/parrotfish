// Badge (DESIGN.md, Components): a state in words (Running, Finished, Stopped), so a status is
// never colour alone. Success, warning and danger for status; accent for running; neutral.

import type { ReactNode } from "react";

export type BadgeTone = "success" | "warning" | "danger" | "accent" | "neutral";

const TONES: Record<BadgeTone, string> = {
  success: "bg-success-soft text-success",
  warning: "bg-warning-soft text-warning",
  danger: "bg-danger-soft text-danger",
  accent: "bg-accent-soft text-accent",
  neutral: "bg-surface-sunken text-text-muted",
};

export interface BadgeProps {
  tone?: BadgeTone;
  /** An icon before the words (decorative). */
  icon?: ReactNode;
  children: ReactNode;
}

export function Badge({ tone = "neutral", icon, children }: BadgeProps) {
  return (
    <span
      className={`inline-flex h-5 items-center gap-1 whitespace-nowrap rounded-full px-2 text-xs font-semibold ${TONES[tone]}`}
    >
      {icon}
      {children}
    </span>
  );
}
