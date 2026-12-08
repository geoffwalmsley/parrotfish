# R reference environment for the TropFishR parity tests.
#
# Pins every dependency so the R outputs are reproducible:
#   - R 4.6.1 (rocker/r-ver, Ubuntu 24.04), with the reference BLAS and LAPACK (below)
#   - TropFishR's CRAN dependencies from the Posit Package Manager snapshot of 2026-11-16
#   - TropFishR itself from GitHub at the commit in reference/TROPFISHR_COMMIT, passed in as
#     TROPFISHR_COMMIT by run_r_reference.sh. The port follows the development version, which
#     has fixes (for example lfqRestructure's addl.sqrt, 7ef59e4) that CRAN's release lacks.
FROM rocker/r-ver:4.6.1

ARG CRAN_SNAPSHOT=https://p3m.dev/cran/__linux__/noble/2026-11-16
ARG TROPFISHR_COMMIT

RUN apt-get update \
    && apt-get install -y --no-install-recommends git ca-certificates \
    && rm -rf /var/lib/apt/lists/*

RUN echo "options(repos = c(CRAN = '${CRAN_SNAPSHOT}'))" >> /usr/local/lib/R/etc/Rprofile.site

# TropFishR's Imports (DESCRIPTION at the pinned commit), apart from base R's stats, utils
# and parallel.
RUN R -q -e "install.packages(c('Matrix', 'msm', 'reshape2', 'MASS', 'ks', 'GenSA', 'GA', 'doParallel'))" \
    && R -q -e "for (p in c('Matrix','msm','reshape2','MASS','ks','GenSA','GA','doParallel')) library(p, character.only = TRUE)"

# A commit id is a hash of the tree, so checking it out is the integrity check.
RUN test -n "${TROPFISHR_COMMIT}" \
    && git clone --quiet https://github.com/tokami/TropFishR.git /tmp/TropFishR \
    && git -C /tmp/TropFishR -c advice.detachedHead=false checkout --quiet --detach "${TROPFISHR_COMMIT}" \
    && test "$(git -C /tmp/TropFishR rev-parse HEAD)" = "${TROPFISHR_COMMIT}" \
    && R CMD INSTALL /tmp/TropFishR \
    && echo "${TROPFISHR_COMMIT}" > /opt/tropfishr-commit.txt \
    && rm -rf /tmp/TropFishR \
    && R -q -e "library(TropFishR); print(packageVersion('TropFishR'))"

# Record the exact package versions in the image.
RUN R -q -e "ip <- installed.packages()[, c('Package', 'Version')]; write.csv(ip[order(ip[, 'Package']), ], '/opt/r-package-versions.csv', row.names = FALSE)"

# lm() (catchCurve) does its QR decomposition with BLAS (dnrm2, ddot, daxpy, dscal) and
# summary.lm() its chol2inv() with LAPACK. rocker/r-ver links R to OpenBLAS, whose kernels are
# chosen for the CPU at run time (and, on Apple Silicon, for what the emulator reports), so the
# last bits of lm() would depend on the machine that ran the reference. The reference BLAS and
# LAPACK (netlib 3.12.0: the algorithms of R's own internal BLAS, as in CRAN's Windows and macOS
# builds) give the same bits on every machine.
RUN MA="$(uname -m)-linux-gnu" \
    && update-alternatives --set "libblas.so.3-${MA}" "/usr/lib/${MA}/blas/libblas.so.3" \
    && update-alternatives --set "liblapack.so.3-${MA}" "/usr/lib/${MA}/lapack/liblapack.so.3" \
    && R -q -e "si <- sessionInfo(); print(c(si\$BLAS, si\$LAPACK)); stopifnot(!grepl('openblas', c(si\$BLAS, si\$LAPACK)))"

COPY run_reference.R /opt/parrotfish-ref/
ENTRYPOINT ["Rscript", "/opt/parrotfish-ref/run_reference.R"]
