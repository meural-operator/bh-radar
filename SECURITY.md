# Security Policy

## Supported Versions

| Version | Supported |
| :--- | :--- |
| `0.1.x` | Yes |

## Input Parsing & Safety Model

`bh-radar` is an offline scientific CLI and library that reads local OGIP FITS event lists, spectra, RMF/RSP matrices, and ARF files via [`astrosat-fits`](https://github.com/meural-operator/astrosat-rs):

- **Memory Safety**: Implemented in 100% safe pure-Rust (`bh-core` and `bh-cli` contain zero `unsafe` code and link zero external C/Fortran scientific parsers).
- **Untrusted FITS Handling**: FITS header parsing, `BINTABLE` heap bounds, and channel dimensions inherit checked arithmetic and explicit bounds validation from `astrosat-fits`.
- **No Network Calls at Runtime**: The compiled `bh-radar` binary performs zero outbound network requests and runs completely offline.

## Reporting a Vulnerability

Please report security vulnerabilities privately via [GitHub Security Advisories](https://github.com/meural-operator/bh-radar/security/advisories/new) rather than opening a public issue. Include reproduction steps, affected version, and minimal sample inputs where possible.
