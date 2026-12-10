#!/bin/bash
# Environment of the article, second part: the packages of current_releases_library.tsv, built from their recorded
# commits (repository, branch, commit) into one library that is placed first in R_LIBS.
# Run from the root of the repository, after setup_system.sh:   bash environment/build_lib.sh
# Library: DIFFPTM_LIB (default environment/lib). Sources: DIFFPTM_SRC (default environment/src).
set -u
export MAKEFLAGS=-j2
L=${DIFFPTM_LIB:-$PWD/environment/lib}; S=${DIFFPTM_SRC:-$PWD/environment/src}; mkdir -p "$L" "$S"; export R_LIBS=$L
# 1. sources at the recorded commits
tail -n +2 environment/current_releases_library.tsv | while IFS=$'\t' read -r pkg version repo branch commit modification; do
  case $repo in https://*) ;; *) continue ;; esac
  [ "$pkg" = prophosqua ] && continue   # not installed: its two statistical steps are in real_data/prophosqua_functions.R
  if [ ! -d "$S/$pkg" ]; then git clone -q --branch "$branch" "$repo" "$S/$pkg"; fi
  git -C "$S/$pkg" checkout -q "$commit" && echo "$pkg $version at $commit"
done
# three dependencies kept at the versions of the Ubuntu system (MsCoreUtils 1.14.1, QFeatures 1.12.0, marray 1.80.0)
dep() { [ -d "$S/$1" ] || git clone -q --branch RELEASE_3_18 "https://github.com/bioc/$1" "$S/$1"; git -C "$S/$1" checkout -q "$2" && echo "$1 at $2"; }
dep MsCoreUtils 3f5f1d51bfd7397755a902ea1a392c3ed67f9235
dep QFeatures fc44d6329f3447a44976015d0ca55007985afa5f
dep marray fe0a90eb6e0ba0927d29d443db6fd678675e33bf
# 2. the two changes of the column "modification": R requirement of matter and prolfqua lowered to R 4.3
grep -q "R (>= 4.3)" "$S/matter/DESCRIPTION" || sed -i 's/R (>= 4.4)/R (>= 4.3)/' "$S/matter/DESCRIPTION"
grep -q "R (>= 4.3)" "$S/prolfqua/DESCRIPTION" || sed -i 's/R (>= 4.6[0-9.]*)/R (>= 4.3)/' "$S/prolfqua/DESCRIPTION"
test -f "$S/prolfqua/R/zzz_compat_R43.R" || echo '`%||%` <- function(x, y) if (is.null(x)) y else x   # base operator of R >= 4.4' > "$S/prolfqua/R/zzz_compat_R43.R"
# 3. installation, in dependency order
inst() { echo "== $1"; R CMD INSTALL --no-docs --no-multiarch --no-test-load --library="$L" "$S/$1" > "$S/install_$1.log" 2>&1 && echo ok || { echo FAILED; tail -5 "$S/install_$1.log"; }; }
for p in data.table limma MsCoreUtils QFeatures marray matter MSstatsConvert MSstats MSstatsTMT MSstatsPTM msqrob2 prolfqua; do inst $p; done
Rscript -e '.libPaths(c(Sys.getenv("R_LIBS"), .libPaths())); for (p in c("data.table","limma","MSstatsConvert","MSstats","MSstatsTMT","MSstatsPTM","msqrob2","matter","prolfqua","QFeatures","marray","lme4","Matrix","statmod")) cat(p, as.character(packageVersion(p)), "\n")'
