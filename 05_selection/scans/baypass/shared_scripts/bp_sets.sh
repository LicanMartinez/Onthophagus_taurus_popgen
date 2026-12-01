# bp_sets.sh  Where each BayPass deme set lives in the repo (sourced by the shared scripts;
# same mapping as bp_sets.R). Remote/staging copies stay flat (<root>/<set>/).
bp_rel() {
    case "$1" in
        demes9)  echo "pop_contrasts" ;;
        demes7b) echo "zz_legacy/demes7b" ;;
        *)       echo "zz_exploratory/deme_sets/$1" ;;
    esac
}
