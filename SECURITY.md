# Security

## Reporting a vulnerability

Please report a vulnerability privately, not in a public issue: on the repository's
[Security tab](https://github.com/geoffwalmsley/parrotfish/security/advisories/new), choose
"Report a vulnerability". You will get a reply there.

This covers the Rust crates, the Python and WebAssembly packages, the web app at
<https://parrotfish.pages.dev> and this repository's workflows. A result that differs from
TropFishR's is a bug, not a vulnerability: open an issue for it.

## What the web app does with your data

Nothing leaves your browser. The app is static files; its Content-Security-Policy allows
requests to its own origin only, and it stores nothing but the theme you chose
(`TECHNICAL.md`, "Web app").
