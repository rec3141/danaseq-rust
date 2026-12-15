#!/usr/bin/env bash
# Exercise the installer offline with tiny archives and stub vendor CLIs.
set -euo pipefail
unset CHECKM_ARCHIVE
root=$(cd "$(dirname "$0")/.." && pwd)
script=$root/download-databases.sh
sandbox=$(mktemp -d)
trap 'rm -rf -- "$sandbox"' EXIT
export fixtures="$sandbox/fixtures"
export PATH="$sandbox/bin:$PATH"
export DANASEQ_ENV_DIR="$sandbox/env"
db="$sandbox/space and 'quote"
mkdir -p "$sandbox/bin" "$fixtures/profiles"

run() { "$script" --db_dir "$db" "$@"; }
reject() {
    if run "$@" > "$sandbox/log" 2>&1; then
        echo "Unexpected success: $*" >&2
        exit 1
    fi
}

cat > "$sandbox/bin/curl" <<'STUB'
#!/usr/bin/env bash
set -eu
while [[ $1 != -o ]]; do shift; done
echo "$3" >> "$fixtures/requests"
case "$3" in
    *ko_list.gz) echo fixture | gzip > "$2" ;;
    *profiles.tar.gz) tar -czf "$2" -C "$fixtures" profiles ;;
    *silva.fasta.gz) printf '>U\nAU\n' | gzip > "$2" ;;
    *Eukaryota.fa.gz)
        [[ -e $fixtures/allow ]] || exit 22
        printf '>fixture\nA\n' | gzip > "$2" ;;
    *gtdbtk_r232_data.tar.gz)
        [[ $3 != https://data.gtdb.ecogenomic.org/* ]] || exit 22
        tar -czf "$2" -C "$fixtures" release232 ;;
    *checkm_data*) echo corrupt > "$2" ;;
    *) exit 2 ;;
esac
STUB

cat > "$sandbox/bin/checkm2" <<'STUB'
#!/usr/bin/env bash
set -eu
[[ "$*" == "database --download --no_write_json_db --path "* ]]
mkdir "$5/CheckM2_database"
echo fixture > "$5/CheckM2_database/uniref100.KO.1.dmnd"
STUB
cat > "$sandbox/bin/checkv" <<'STUB'
#!/usr/bin/env bash
set -eu
[[ $1 == download_database ]]
d=$2/checkv-db-v1/hmm_db
mkdir -p "$d/checkv_hmms"
echo fixture > "$d/checkv_hmms.tsv"
STUB

cat > "$sandbox/bin/genomad" <<'STUB'
#!/usr/bin/env bash
set -eu
[[ $1 == download-database ]]
mkdir "$2/genomad_db"
for file in genomad_db genomad_db_h genomad_db.index genomad_marker_metadata.tsv; do
    echo fixture > "$2/genomad_db/$file"
done
STUB
chmod +x "$sandbox/bin/"*

run --list > /dev/null
run --all --dry-run > "$sandbox/preview"
[[ $(wc -l < "$sandbox/preview") == 8 && ! -e $db && ! -e $fixtures/requests ]]
reject --unknown
reject --db_dir
reject --check --silva
[[ ! -e $db ]]

reject --metaeuk
reject --checkm
grep -q 'SHA-256 mismatch' "$sandbox/log"
echo invalid > "$fixtures/local.tar.gz"
cp "$fixtures/requests" "$sandbox/local-before"
CHECKM_ARCHIVE="$fixtures/local.tar.gz" reject --checkm
grep -q 'SHA-256 mismatch' "$sandbox/log"
cmp "$fixtures/requests" "$sandbox/local-before"
reject --kofam
[[ ! -e $db/metaeuk_db && ! -e $db/checkm_data && ! -e $db/kofam_db ]]
[[ -z $(find "$db" -name '.download.*' -print) ]]
echo fixture > "$fixtures/profiles/test.hmm"
run --kofam --checkm2
printf 'silva\n' | run 2> "$sandbox/prompt"
[[ $(cat "$db/silva_db/SILVA_138.2_SSURef_NR99.fasta") == $'>U\nAT' ]]
run --check --kofam --checkm2 --silva
cp "$fixtures/requests" "$sandbox/before"
run --kofam --checkm2 --silva
cmp "$fixtures/requests" "$sandbox/before"
run --env 2> "$sandbox/warnings" > "$sandbox/exports"
source "$sandbox/exports"
[[ $KOFAM_DB_DIR == "$db/kofam_db" && -s $CHECKM2DB && $SILVA_DB_DIR == "$db/silva_db" ]]

mkdir "$db/metaeuk_db"
echo keep > "$db/metaeuk_db/Eukaryota.fa"
reject --metaeuk
[[ $(cat "$db/metaeuk_db/Eukaryota.fa") == keep ]]
cmp "$fixtures/requests" "$sandbox/before"

# A danaSeq CheckM installation supplies the source HMM collection.
mkdir -p "$db/checkm_data/hmms"
hmm="$db/checkm_data/hmms/checkm.hmm"
printf 'HMMER3/f\nNAME  other\nACC   PF00000.1\n//\n' > "$hmm"
reject --checkm
[[ ! -e $db/checkm_data/domain_207.hmm ]]
grep -Eo '(PF|TIGR)[0-9]{5}' "$root/danaseq-rs/data/marker_sets.json" | sort -u |
    awk '{print "HMMER3/f\nNAME  example\nACC   "$1".3\n//"}' >> "$hmm"
run --checkm
run --check --checkm
[[ $(grep -c '^ACC' "$db/checkm_data/domain_207.hmm") == 207 ]]
cmp "$fixtures/requests" "$sandbox/before"

mv "$db/metaeuk_db" "$sandbox/kept"
touch "$fixtures/allow"
for file in taxonomy/gtdb_taxonomy.tsv radii/gtdb_radii.tsv metadata/metadata.txt \
    skani/database/markers.bin msa/gtdb_r232_{bac120,ar53}.faa; do
    mkdir -p "$fixtures/release232/${file%/*}"
    echo fixture > "$fixtures/release232/$file"
done
run --all
run --check
[[ $(cat "$db/gtdbtk_db/.gtdbtk_release") == r232 ]]
echo damage >> "$db/checkm_data/domain_207.hmm"
reject --check --checkm
echo "Database installer checks passed."
