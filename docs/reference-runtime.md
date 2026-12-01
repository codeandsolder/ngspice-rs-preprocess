# Independent reference runtime

CI consumes the existing digest-pinned native packages via
`.sccache-runtime-packages`. The base is the independent ngspice 47
distribution from
[ci-ngspice47-debian13-x86_64-r1](https://github.com/codeandsolder/ngspice/releases/tag/ci-ngspice47-debian13-x86_64-r1).
The supplemental logic package contains only the code model and its build
provenance. Both use the stable installation prefix `/opt/ngspice-47`.

Hosted CI verifies archive digests before installation. Managed CI uses the
existing immutable runtime profile broker; its request key includes both
archive digests and its catalog also binds the exact base image. No separate
compiler cache, source-install directory or per-candidate reference build is
needed. The broker owns concurrent and atomic profile provisioning.

Before accepting the reference, the source-archive gate verifies the actual
installed file names and SHA-256 values against
`.github/scripts/reference-runtime.sha256`, verifies the independent module's
source and recipe identity against the packaged input manifest, and executes
ngspice's version and analog gain and supplemental logic probes using both
SPARSE and KLU in the actual test runtime. Missing, changed or unexpected files and mismatched source
recipes are errors. Independent numerical tests and both existing logic
examples still execute on every candidate.

## Qualifying a changed reference

1. Rebuild only the supplemental package with
   `bash .github/scripts/build-reference-logic-package.sh /absolute/new/build/directory`.
   The recipe pins the upstream archive, scanner patch, base package digest,
   managed build image and configuration. It records compiler identity,
   development-package versions and a sorted complete input digest list.
   Configuration is performed without native-action reporting because
   Autoconf inspects compiler stderr. Actual cmpp and module compilation use
   the managed compiler wrapper with action reporting.
2. Inspect the package's dependencies, contents and ABI, and publish its
   immutable archive with the corresponding recipe revision. The reference
   release is separate from application package releases.
3. Pin the new archive SHA-256 and HTTPS URL in the native-package manifest.
   Generate the reference-runtime checksum list from the verified base and
   supplemental archive payloads, not an arbitrary installed simulator:
   extract both packages into a clean staging directory, enter its
   `opt/ngspice-47`, and run
   `find . -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum`.
   Review the resulting exact file set and hashes.
4. Execute the real ABI and integrity regressions in the new profile and the
   normal source-archive gate. A changed recipe without a new qualified
   package fails explicitly; CI must not silently compile or select another
   simulator.

The supplemental build image has the same GCC 14.2.0 compiler bytes and
Debian 13 libc/development, Flex and Bison package versions as the base
reference build. Its newer managed runtime includes native tool-discovery
tracing support. Both build image and actual compiler provenance are
recorded in the supplemental package. Binary digests identify the actual
published artifacts; this is not a claim of bit-reproducible upstream builds.
