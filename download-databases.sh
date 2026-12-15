#!/usr/bin/env bash
# Adapted from https://github.com/rec3141/danaSeq/blob/27aecf047377de14ad186b2f99eb93413fc0ad7f/download-databases.sh
# MIT License
#
# Copyright (c) 2025 dānaSeq Development Team
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

set -euo pipefail
export LC_ALL=C
root=$(cd "$(dirname "$0")" && pwd -P)
DB_DIR="$root/databases"
downloads="checkm checkm2 kofam silva metaeuk checkv genomad gtdbtk"
selection=()
mode=install
busco_input=

die() { echo "Error: $*" >&2; exit 1; }
usage() {
    cat <<'USAGE'
Usage: ./download-databases.sh [--db_dir PATH] [MODE] [DATABASE ...]
With no selection the installer prompts for names. The default store is
databases/ beside this script. Supply multiple flags to share one directory.

  --checkm     CheckM 2015 profiles and Rust domain_207.hmm
  --checkm2    UniRef100 DIAMOND file (requires upstream checkm2)
  --kofam      GenomeNet profiles and ko_list
  --silva      SILVA 138.2 SSU and LSU NR99 nucleotide FASTAs
  --metaeuk    OrthoDB 11 Eukaryota protein FASTA
  --checkv     CheckV data (requires upstream checkv)
  --genomad    geNomad data (requires upstream genomad)
  --gtdbtk     GTDB-Tk r232 package (~61 GB compressed + ~98 GB extracted)
  --all        All eight downloads, including GTDB-Tk
  --busco-hmms PATH   Build an EukODB from local HMMs with busco-euk-rs

  --list, --help      Show this list and exit
  --dry-run           Preview destinations without writing or downloading
  --check             Check selected layouts offline (default: all eight)
  --env               Print Bash exports for available databases only

Set DANASEQ_ENV_DIR to use dana-mag-quality/bin under a danaSeq environment
root. Otherwise upstream download commands must be on PATH ahead of shims.
Set CHECKM_ARCHIVE to reuse a local checkm_data_2015_01_16.tar.gz.
CheckM2 models come from the upstream software package. Licensed KEGG data,
eggNOG FASTA/annotations and other custom reference catalogs are user inputs.
USAGE
}

add() {
    case "$1" in
        all) for name in $downloads; do add "$name"; done ;;
        checkm|checkm2|kofam|silva|metaeuk|checkv|genomad|gtdbtk|busco)
            selection+=("$1") ;;
        *) die "Unknown database '$1'. See --list." ;;
    esac
}
while (($#)); do
    case "$1" in
        --help|-h|--list) usage; exit ;;
        --db_dir|--dir|--db-dir|--busco-hmms)
            [[ -n ${2:-} && $2 != --* ]] || die "$1 needs a path"
            if [[ $1 == --busco-hmms ]]; then busco_input=$2; add busco
            else DB_DIR=$2; fi
            shift ;;
        --dry-run|--check|--env)
            [[ $mode == install ]] || die "Choose one mode"
            mode=${1#--} ;;
        --*) add "${1#--}" ;;
        *) die "Unknown argument '$1'. See --list." ;;
    esac
    shift
done
[[ $DB_DIR == /* ]] || DB_DIR="$PWD/$DB_DIR"
if (( ${#selection[@]} == 0 )); then
    if [[ $mode == install ]]; then
        usage >&2
        printf 'Database names separated by spaces (empty to cancel): ' >&2
        read -r -a choices || exit 0
        for choice in "${choices[@]}"; do add "${choice#--}"; done
        (( ${#selection[@]} )) || exit 0
    else
        add all
        if [[ $mode == env ]]; then add busco; fi
    fi
fi

marker_ids() {
    grep -Eo '(PF|TIGR)[0-9]{5}' "$root/danaseq-rs/data/marker_sets.json" | sort -u
}

# Match the accession without its version, retaining complete HMMER records.
markers() {
    marker_ids | awk '
        NR==FNR {want[$1]=1; next}
        /^HMMER3/ {header=$0 ORS; active=0; next}
        header && $1!="ACC" {header=header $0 ORS; next}
        $1=="ACC" {
            split($2,a,/[.]/)
            active=(a[1] in want)
            if (active) {
                if (!header || seen[a[1]]++) exit 1
                printf "%s",header
            }
            header=""
        }
        active {print}
        active && /^\/\// {active=0; n++}
        END {if (n!=207 || active) exit 1}
    ' - "$1"
}

check_layout() {
    local d=$2 file
    case "$1" in
        checkm)
            file="$d/domain_207.hmm"
            [[ -s $file ]] && markers "$file" | cmp -s - "$file" ;;
        checkm2) [[ -f $d/checkm2.dmnd && -s $d/checkm2.dmnd ]] ;;
        kofam)
            [[ -s $d/ko_list && -d $d/profiles ]] &&
                [[ -n $(find "$d/profiles" -type f -name '*.hmm' -size +0c -print -quit) ]] ;;
        silva)
            for file in SSU LSU; do
                grep -qm1 '^>' "$d/SILVA_138.2_${file}Ref_NR99.fasta" || return 1
            done ;;
        metaeuk) grep -qm1 '^>' "$d/Eukaryota.fa" ;;
        checkv) [[ -d $d/hmm_db/checkv_hmms && -s $d/hmm_db/checkv_hmms.tsv ]] ;;
        genomad)
            [[ -s $d/genomad_db && -s $d/genomad_db_h && -s $d/genomad_marker_metadata.tsv &&
               ( -s $d/genomad_db.index || -s $d/genomad_mini_db.index ) ]] ;;
        gtdbtk)
            for file in taxonomy/gtdb_taxonomy.tsv radii/gtdb_radii.tsv metadata/metadata.txt \
                skani/database/markers.bin msa/gtdb_r232_{bac120,ar53}.faa; do
                [[ -s $d/$file ]] || return 1
            done ;;
        busco) [[ -s $d/euk.eukodb ]] ;;
    esac
}

fetch() {
    curl -q -fL --retry 3 --connect-timeout 30 --speed-limit 1 --speed-time 120 -o "$stage/archive.gz" "$1"
}

helper() {
    local bin=${DANASEQ_ENV_DIR:-}/dana-mag-quality/bin/$1
    if [[ -n ${DANASEQ_ENV_DIR:-} && -x $bin ]]; then printf '%s\n' "$bin"
    else command -v "$1"; fi
}

download() {
    local d=$2 archive="$stage/archive.gz" url digest file bin base name
    case "$1" in
        checkm)
            if [[ -n ${CHECKM_ARCHIVE:-} ]]; then
                archive=$CHECKM_ARCHIVE
            else
                fetch https://zenodo.org/records/7401545/files/checkm_data_2015_01_16.tar.gz
            fi
            if command -v sha256sum >/dev/null; then digest=$(sha256sum < "$archive")
            else digest=$(shasum -a 256 < "$archive"); fi
            [[ ${digest%% *} == 971ec469348bd6c3d9eb96142f567f12443310fa06c1892643940f35f86ac92c ]] ||
                die "CheckM SHA-256 mismatch"
            mkdir "$d"
            tar -xzf "$archive" -C "$d"
            markers "$d/hmms/checkm.hmm" > "$d/domain_207.hmm" ;;
        kofam)
            base=https://www.genome.jp/ftp/db/kofam
            mkdir "$d"
            fetch "$base/ko_list.gz"
            gzip -dc "$archive" > "$d/ko_list"
            fetch "$base/profiles.tar.gz"
            tar -xzf "$archive" -C "$d" ;;
        silva)
            base=https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports
            mkdir "$d"
            for name in SILVA_138.2_{SSU,LSU}Ref_NR99; do
                fetch "$base/${name}_tax_silva.fasta.gz"
                gzip -dc "$archive" | sed '/^[^>]/s/U/T/g' > "$d/$name.fasta"
            done ;;
        metaeuk)
            mkdir "$d"
            fetch https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/Eukaryota.fa.gz
            gzip -dc "$archive" > "$d/Eukaryota.fa" ;;
        gtdbtk)
            url=release232/232.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz
            fetch "https://data.gtdb.ecogenomic.org/releases/$url" ||
                fetch "https://data.ace.uq.edu.au/public/gtdb/data/releases/$url" ||
                fetch "https://data.gtdb.aau.ecogenomic.org/releases/$url"
            mkdir "$d"
            tar -xzf "$archive" --strip-components=1 -C "$d"
            echo r232 > "$d/.gtdbtk_release" ;;
        checkm2)
            bin=$(helper checkm2) || die "Install upstream CheckM2 or set DANASEQ_ENV_DIR"
            mkdir "$d"
            "$bin" database --download --no_write_json_db --path "$d"
            for file in "$d"/*/*.dmnd "$d"/*.dmnd; do
                [[ -s $file ]] || continue
                if [[ $file != "$d/checkm2.dmnd" ]]; then ln -s "${file#"$d"/}" "$d/checkm2.dmnd"; fi
                break
            done ;;
        checkv)
            bin=$(helper checkv) || die "Install CheckV or set DANASEQ_ENV_DIR"
            "$bin" download_database "$stage"
            mv "$stage"/checkv-db-v* "$d" ;;
        genomad)
            bin=$(helper genomad) || die "Install geNomad or set DANASEQ_ENV_DIR"
            "$bin" download-database "$stage" ;;
        busco)
            bin="$root/busco-euk-rs/target/release/busco-euk-rs"
            if [[ ! -x $bin ]]; then bin=$(command -v busco-euk-rs) || die "Build busco-euk-rs first"; fi
            [[ -e $busco_input ]] || die "Supply --busco-hmms PATH"
            mkdir "$d"
            "$bin" build-odb --hmms "$busco_input" -o "$d/euk.eukodb" ;;
    esac
}

emit_env() {
    local d=$2 bin package
    case "$1" in
        checkm) printf 'export DANASEQ_HMM_DB=%q\n' "$d/domain_207.hmm" ;;
        checkm2)
            printf 'export CHECKM2DB=%q\n' "$d/checkm2.dmnd"
            bin=$(helper checkm2 || true)
            for package in "${bin%/*}"/../lib/python*/site-packages/checkm2; do
                [[ -n $bin ]] || break
                if [[ -s $package/models/general_model_COMP.gbm && -s $package/data/feature_ordering.json ]]; then
                    printf 'export CHECKM2_MODELS_DIR=%q\nexport CHECKM2_DATA_DIR=%q\n' "$package/models" "$package/data"
                    return
                fi
            done
            echo "CheckM2 models not detected. Supply CHECKM2_MODELS_DIR and CHECKM2_DATA_DIR separately." >&2 ;;
        busco) printf 'export BUSCO_EUK_ODB=%q\n' "$d/euk.eukodb" ;;
        gtdbtk) printf 'export GTDBTK_DATA_PATH=%q\n' "$d" ;;
        *) printf 'export %s_DB_DIR=%q\n' "$(echo "$1" | tr 'a-z' 'A-Z')" "$d" ;;
    esac
}

# Keep the work directory and final path on the same filesystem.
install_db() (
    local db=$1 dest=$2 stage tmp
    mkdir -p "$DB_DIR"
    stage=$(mktemp -d "$DB_DIR/.download.XXXXXXXX")
    trap 'rm -rf -- "$stage"' EXIT
    tmp="$stage/${dest##*/}"
    if [[ $db == checkm && -s $dest/hmms/checkm.hmm && ! -e $dest/domain_207.hmm ]]; then
        mkdir "$tmp"
        markers "$dest/hmms/checkm.hmm" > "$tmp/domain_207.hmm"
        check_layout checkm "$tmp" || die "Incomplete marker set"
        ln "$tmp/domain_207.hmm" "$dest/domain_207.hmm"
    else
        [[ ! -e $dest && ! -L $dest ]] || die "Incomplete database at $dest. Choose another --db_dir or move it aside."
        download "$db" "$tmp"
        check_layout "$db" "$tmp" || die "Invalid $db layout. No database installed."
        [[ ! -e $dest && ! -L $dest ]] || die "$dest appeared during download"
        mv "$tmp" "$dest"
    fi
)

status=0
for db in "${selection[@]}"; do
    dest="$DB_DIR/${db}_db"
    if [[ $db == checkm ]]; then dest="$DB_DIR/checkm_data"; fi
    if [[ $mode == dry-run ]]; then
        printf '%s -> %s\n' "$db" "$dest"
    elif [[ -d $dest ]] && check_layout "$db" "$dest"; then
        if [[ $mode == env ]]; then emit_env "$db" "$dest"
        else echo "Ready: $dest"; fi
    elif [[ $mode == check ]]; then
        echo "Missing or incomplete: $dest" >&2
        status=1
    elif [[ $mode == install ]]; then
        echo "Preparing $dest" >&2
        install_db "$db" "$dest"
        echo "Installed: $dest"
    fi
done
exit "$status"
