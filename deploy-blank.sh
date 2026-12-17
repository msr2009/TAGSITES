#!/usr/bin/env bash
# deploy-blank.sh — template for pushing TAGSITES to shinyapps.io
#
# This is the tracked, account-free copy of the deploy script. The working copy, deploy.sh,
# is gitignored because it carries your account name and app id. To set one up:
#
#   1. Copy it:            cp deploy-blank.sh deploy.sh && chmod +x deploy.sh
#
#   2. Install the client in the Python 3.10 environment you deploy from (shinyapps.io
#      provisions the interpreter version it sees, and rs3 caps Python at 3.10 — see
#      CLAUDE.md "Version pinning"):
#          pip install rsconnect-python
#
#   3. Register your shinyapps.io account once per machine. On shinyapps.io go to
#      Account -> Tokens -> Show, then:
#          rsconnect add --account <ACCOUNT> --name <ACCOUNT> --token <TOKEN> --secret <SECRET>
#      The token and secret stay in rsconnect's own config, never in this script.
#
#   4. Fill in the two values below (or export them as environment variables):
#        RSCONNECT_NAME    the server nickname given to --name in step 3 (usually the
#                          account name, the <ACCOUNT> in https://<ACCOUNT>.shinyapps.io/)
#        RSCONNECT_APP_ID  the numeric id of an existing app, to update it in place. Leave
#                          it empty for the first deploy: a new app is created and its id
#                          is printed (also visible in the app's URL on the shinyapps.io
#                          dashboard). Put that id here so later deploys update the same
#                          app instead of creating another one.
#
#   5. Optional: a UCSC BLAT API key in ucsc.local.json (gitignored) enables the fast
#      off-target region screen; without it the app falls back to EBI. See the NOTE in
#      EXCLUDES below: that file must ship inside the bundle.
#
# Run from the repo root:   ./deploy.sh
# Dry run (lists what would ship, uploads nothing):   ./deploy.sh --manifest
# Deploy with uncommitted changes:                    ./deploy.sh --force
#
# The bundle is built from the WORKING TREE, not from HEAD, so uncommitted edits
# go live. The script lists any that would ship and stops; --force proceeds.
#
# WHY THIS SCRIPT EXISTS, AND WHY .rscignore DOES NOT WORK
#
# .rscignore is an R rsconnect feature. rsconnect-python does NOT read it — the
# string appears nowhere in the package (verified against 1.31.1), and a test
# bundle built with a .rscignore listing two paths included both of them, plus
# the .rscignore file itself. Every exclusion must be passed as -x/--exclude.
#
# rsconnect-python excludes only these on its own: .git/ .svn/ __pycache__/
# node_modules/ renv/ packrat/ rsconnect/ rsconnect-python/ .Rproj.user/
# (bundle.py:69-80). Everything else below has to be named explicitly.
#
# Without these flags the bundle is ~10 GB, nearly all of it data/. With them it
# is a few MB.

set -euo pipefail

# ── fill these in (see step 4 above), or export them before running ──────────
RSCONNECT_NAME="${RSCONNECT_NAME:-}"        # e.g. myaccount
RSCONNECT_APP_ID="${RSCONNECT_APP_ID:-}"    # e.g. 12345678; empty = create a new app

ENTRYPOINT="app_modular:app"

EXCLUDES=(
  # ── Large directories that must never ship ──────────────────────────────
  -x 'data/'                       # 9.7 GB of run outputs
  -x 'USERDATA/'
  -x 'webservice-clients/'         # 188 MB vendored EBI client repo, 176 MB of
                                   # it Java .jars. Reference only: the app uses
                                   # scripts/ncbiblast.py etc. and clients_folder
                                   # points at scripts/, never here.
  -x 'notebooks/'                  # 7.7 MB dev notebooks
  -x '.ipynb_checkpoints/'         # 5.7 MB Jupyter autosaves
  -x 'scripts/uniprot_species/'    # 7.5 MB species flat file + notebook
  -x 'uniprot_species.flat.txt'
  -x 'yeast_tag_rescue_analysis/'  # 15 MB yeast tagging comparison, analysis only
  -x 'WORMPRO/'                    # local exploration tables
  -x 'analysis_scratch/'           # local analysis notes and tables

  # NOTE: ucsc.local.json is gitignored but MUST ship — shinyapps.io has no
  # secrets mechanism, so the UCSC BLAT API key travels inside this private
  # bundle (scripts/offtarget_blat.py). rsconnect does not read .gitignore, so
  # it is included automatically; do not add an -x for it.

  # ── Dev-only ────────────────────────────────────────────────────────────
  -x 'tests/'
  -x 'CLAUDE.md'
  # environment.yml, docs/ and the run_tag_sites*.py CLI entry points ship so the in-app
  # "Download App" zip is runnable (requirements.txt stays the deploy manifest)
  -x '.claude/'
  -x 'deploy.sh'
  -x 'deploy-blank.sh'
  -x 'PLAN.md'
  -x 'docs/LOCAL_DATABASE_JORGENSEN.md'
  -x 'docs/DEEPTMHMM2_RECOMPUTE_PLAN.md'
  -x 'docs/DEEPTMHMM2_GPU_RUNBOOK.md'
  -x 'docs/drive/'

  # ── Caches and editor leftovers ─────────────────────────────────────────
  -x '.pytest_cache/'
  -x '.ruff_cache/'
  # rsconnect's own __pycache__ rule only matches at the top level, so nested
  # ones (modules/, scripts/, utils/) leak: 133 .pyc files, 73 of them stale
  # cpython-312 from before the Python 3.10 downgrade. Only the '**/*.pyc' form
  # catches them — '**/__pycache__/' and '*/__pycache__/' both fail to.
  -x '**/*.pyc'
  -x '*~'                          # vim backups AND .*.un~ undo files
  -x '.rscignore'
  -x '.smbdelete*'
  -x '.DS_Store'

  # ── Scripts the running app never imports ───────────────────────────────
  # Kept deliberately small. scripts/ is only ~2 MB in total, and
  # scripts/providers.py:89 resolves backends via importlib.import_module, so
  # *_remote.py / *_local.py / *_bulk.py are invisible to static analysis and
  # must NOT be excluded on the strength of an import scan. Only entrypoints
  # confirmed unreachable are listed.
  -x 'scripts/batch_run_tag_sites.py'
  -x 'scripts/batch_plot_tagsites.py'
  -x 'scripts/batch_rescore_tagsites.py'
  -x 'scripts/proteome_run.py'
  -x 'scripts/build_score_testing_set.py'
  -x 'scripts/build_heatmap_images.py'
  -x 'scripts/local_AF2_prediction.py'
  -x 'scripts/design_guides_across_region.py'
  -x 'scripts/get_species_taxonomy.py'
  -x 'scripts/dpy-5.guides'
  -x 'scripts/tmp*'
  -x 'scripts/distributions/'
  -x 'scripts/export_tag_site_table.py'
  -x 'scripts/terminal_tag_choice.py'

  # ── Local-only files; gitignored, but .gitignore is not read by rsconnect ──
  -x 'batch.config.remote.json'
  -x '_genewise.rc.fa'
  -x 'deeptmhmm_stress_results.json'
  -x 'hat3.seed'
  -x 'pre'
  -x 'docs/ANNOTATE_INTERNAL_TAGS.md'
  -x 'docs/SUGGESTED_SITES_REVISION.md'
)

# ── Arguments ───────────────────────────────────────────────────────────────
MANIFEST_ONLY=0
FORCE=0
for arg in "$@"; do
  case "$arg" in
    --manifest) MANIFEST_ONLY=1 ;;
    --force)    FORCE=1 ;;
    *) echo "unknown argument: $arg (expected --manifest and/or --force)" >&2; exit 2 ;;
  esac
done

# ── Stage the tree on local disk ────────────────────────────────────────────
# rsconnect enumerates every file under the source directory and applies -x only
# afterwards, so deploying straight from a tree holding data/ means walking ~642k
# files — and on a network volume that is minutes of stat calls to build a 5 MB
# bundle. Copying the light part of the tree to local disk first makes it instant.
#
# This coarse list only drops the heavy directories; EXCLUDES above still decides
# what actually ships, so there is no second exclusion list to keep in sync. A
# directory named here must also be named there, never the other way round.
STAGE_EXCLUDES=(
  --exclude '.git/'
  --exclude 'data/'
  --exclude 'USERDATA/'
  --exclude 'webservice-clients/'
  --exclude 'notebooks/'
  --exclude '.ipynb_checkpoints/'
  --exclude 'yeast_tag_rescue_analysis/'
  --exclude 'WORMPRO/'
  --exclude 'analysis_scratch/'
  --exclude 'scripts/uniprot_species/'
  --exclude '__pycache__/'
  --exclude '.pytest_cache/'
  --exclude '.ruff_cache/'
)
SRC="$PWD"
STAGE="$(mktemp -d "${TMPDIR:-/tmp}/tagsites-deploy.XXXXXX")"
# the staging copy is transient: removed however this script exits
trap 'rm -rf "$STAGE"' EXIT
echo "Staging the tree in $STAGE ..."
rsync -a "${STAGE_EXCLUDES[@]}" "$SRC"/ "$STAGE"/
cd "$STAGE"

# ── What the bundle would contain ───────────────────────────────────────────
# A stray manifest.json changes how a later deploy resolves dependencies, but this
# one is written inside the staging copy and dies with it.
rsconnect write-manifest shiny . --entrypoint "$ENTRYPOINT" --overwrite "${EXCLUDES[@]}"

python - <<'PY'
import json, os
m = json.load(open("manifest.json"))
files = sorted(m["files"])
total = sum(os.path.getsize(f) for f in files if os.path.exists(f))
print("\n{} files, {:.1f} MB".format(len(files), total / 1e6))
for f in files:
    if os.path.exists(f) and os.path.getsize(f) > 500_000:
        print("  large: {:.1f} MB  {}".format(os.path.getsize(f) / 1e6, f))
PY

if [[ "$MANIFEST_ONLY" == 1 ]]; then
  exit 0
fi

# ── Warn about uncommitted work that would ship ─────────────────────────────
# manifest.json is exactly what the bundle will contain, so intersecting it with
# git's dirty paths names the deployed files that differ from the last commit.
set +e
SRC="$SRC" python - <<'PY'
import json, os, subprocess, sys

src = os.environ["SRC"]
deployed = {os.path.normpath(p) for p in json.load(open("manifest.json"))["files"]}
try:
    out = subprocess.run(["git", "-C", src, "status", "--porcelain", "-z", "-uall"],
                         capture_output=True, text=True, check=True).stdout
except Exception as exc:
    print(f"Note: could not read git status ({exc}); skipping the uncommitted check")
    sys.exit(0)

modified, untracked = [], []
fields, i = out.split("\0"), 0
while i < len(fields):
    entry = fields[i]
    i += 1
    if not entry:
        continue
    code, path = entry[:2], entry[3:]
    if code[0] in "RC":   # a rename/copy carries its old path in the next field
        i += 1
    p = os.path.normpath(path)
    if p in deployed:
        (untracked if code == "??" else modified).append((code.strip(), p))

if not modified and not untracked:
    sys.exit(0)
print("\nUncommitted changes in files that would be deployed:")
for code, p in sorted(modified, key=lambda r: r[1]):
    print(f"  {code:<2}  {p}")
for _, p in sorted(untracked, key=lambda r: r[1]):
    print(f"  ??  {p}  (untracked)")
n = len(modified) + len(untracked)
print(f"\n{n} file(s). The bundle ships the working tree, not HEAD, so these go live.")
sys.exit(3)
PY
DIRTY=$?
set -e

if [[ "$DIRTY" == 3 ]]; then
  if [[ "$FORCE" == 1 ]]; then
    echo "--force given: deploying the working tree anyway."
  else
    echo "Refusing to deploy. Commit them, or re-run with --force." >&2
    exit 1
  fi
elif [[ "$DIRTY" != 0 ]]; then
  exit "$DIRTY"
fi

# rsconnect would otherwise bundle this file, and a manifest.json inside the bundle
# changes how the server resolves dependencies
rm -f manifest.json

if [[ -z "$RSCONNECT_NAME" ]]; then
  echo "Set RSCONNECT_NAME (the server nickname from 'rsconnect add'); see the header." >&2
  exit 1
fi

# with an app id the existing app is updated in place; without one a new app is created
APP_ARGS=()
if [[ -n "$RSCONNECT_APP_ID" ]]; then
  APP_ARGS=(-a "$RSCONNECT_APP_ID")
else
  echo "RSCONNECT_APP_ID is empty: deploying as a NEW app. Record the id it prints." >&2
fi
rsconnect deploy shiny . -n "$RSCONNECT_NAME" ${APP_ARGS[@]+"${APP_ARGS[@]}"} --entrypoint "$ENTRYPOINT" \
  "${EXCLUDES[@]}"
