# shellcheck shell=bash
# FASTA collection helpers.
# This file is sourced by workflow/support/gg_util.sh.

get_fasta_extensions_for_grep() {
  printf -- "-e %s " ".fa$" ".fa.gz$" ".fas$" ".fas.gz$" ".fasta$" ".fasta.gz$" ".fna$" ".fna.gz$"
}

gg_find_fasta_files() {
  local search_dir=$1
  local maxdepth=${2:-1}
  if [[ -z "${search_dir}" || ! -d "${search_dir}" ]]; then
    return 0
  fi
  find -H "${search_dir}" -maxdepth "${maxdepth}" -type f ! -name '.*' \
  \( -name "*.fa" -o -name "*.fa.gz" -o -name "*.fas" -o -name "*.fas.gz" -o -name "*.fasta" -o -name "*.fasta.gz" -o -name "*.fna" -o -name "*.fna.gz" \) \
  | sort
}

gg_find_file_basenames() {
  local search_dir=$1
  local name_pattern=${2:-*}
  local maxdepth=${3:-1}
  if [[ -z "${search_dir}" || ! -d "${search_dir}" ]]; then
    return 0
  fi
  find -H "${search_dir}" -maxdepth "${maxdepth}" -type f ! -name '.*' -name "${name_pattern}" \
  | awk -F'/' '{print $NF}' \
  | sort
}

is_species_set_identical() {
  local return_flag=0
  local dir1=$1
  local dir2=$2
  if [[ ! -d "${dir1}" || ! -d "${dir2}" ]]; then
    echo "Directory not found for species-set comparison: ${dir1} / ${dir2}"
    return 1
  fi
  local files1=()
  local files2=()
  local f
  shopt -s nullglob dotglob
  for f in "${dir1}"/*; do
    [[ -f "${f}" ]] || continue
    [[ "$(basename "${f}")" == .* ]] && continue
    files1+=( "${f}" )
  done
  for f in "${dir2}"/*; do
    [[ -f "${f}" ]] || continue
    [[ "$(basename "${f}")" == .* ]] && continue
    files2+=( "${f}" )
  done
  shopt -u nullglob dotglob
  local sp1=()
  local sp2=()
  for f in "${files1[@]}"; do
    sp1+=( "$(gg_species_name_from_path_or_dot "${f}")" )
  done
  for f in "${files2[@]}"; do
    sp2+=( "$(gg_species_name_from_path_or_dot "${f}")" )
  done
  local sp1_unique=()
  local sp2_unique=()
  local sp_name
  while IFS= read -r sp_name; do
    sp1_unique+=( "${sp_name}" )
  done < <(printf '%s\n' "${sp1[@]}" | sort -u)
  while IFS= read -r sp_name; do
    sp2_unique+=( "${sp_name}" )
  done < <(printf '%s\n' "${sp2[@]}" | sort -u)
  sp1=( "${sp1_unique[@]}" )
  sp2=( "${sp2_unique[@]}" )
  local num_sp1=${#sp1[@]}
  local num_sp2=${#sp2[@]}
  if [[ ${num_sp1} -ne ${num_sp2} ]]; then
    echo "Number of unique species in ${dir1} and ${dir2} are different."
    return_flag=1
  fi
  if [[ "${sp1[*]}" != "${sp2[*]}" ]]; then
    echo "Species names are different between ${dir1} and ${dir2}"
    echo "dir1 (${dir1}): ${sp1[*]}"
    echo "dir2 (${dir2}): ${sp2[*]}"
    return_flag=1
  fi
  return "${return_flag}"
}
