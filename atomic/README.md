# chianti-tools atomic-data inventory

This is the restored atomic-data inventory for the v0.6.8 public-source candidate. The 56 previously omitted files supplied by the maintainer are included here with original bytes, including the high-temperature manifest. See RESTORED-DATA-SHA256.json for their identities. This restoration does not establish permission to redistribute any dataset.

| Directory | Data / primary reference |
|---|---|
| [auger](auger/README.md) | Kaastra & Mewe (1993), A&AS 97, 443 |
| [col](col/README.md) | Voronov (1997); C25 DereRatio (reference capture) |
| [compton](compton/README.md) | XSTAR-derived superwind reference; exact generating release unverified |
| [cooling](cooling/README.md) | Gnat & Ferland (2012), ApJS 199, 20 |
| [cx](cx/README.md) | MAPPINGS CHXDAT; Kingdon & Ferland (1996) and compilation references |
| [die](die/README.md) | Historical HDR/LDR; Badnell 2023 DR |
| [rec](rec/README.md) | Badnell (2006), 2023 RR |
| [photo](photo/README.md) | Verner & Yakovlev (1995); Verner et al. (1996) |
| [sec](sec/README.md) | Furlanetto & Stoever (2010) |
| [manifests](manifests/README.md) | Versioned checksums, provenance and scope |

Every subdirectory has a README specifying its files, original sources and limitations. Original upstream descriptions are preserved. This directory contains third-party data; software GPL licensing does not automatically apply to them. The exact 2023 Badnell files and C25 scaling extraction are restored for maintainer use; redistribution clearance remains pending. Check source-specific terms before public GitHub, Zenodo or wheel publication. Existing physical qualification limits, approximate high-T fallback and missing channels remain unchanged.

The high-temperature loader requires explicit opt-in and exact verified inputs. The original manifest and files are restored; its public_distribution flag and numerical scope remain unchanged.
