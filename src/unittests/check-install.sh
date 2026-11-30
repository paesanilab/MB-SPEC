#!/bin/sh
set -eu

case $# in
    1) bin="$1/bin"; data="$1/share/mb-spec" ;;
    2) bin=$1; data=$2 ;;
    *) echo "Usage: $0 INSTALL_PREFIX | BIN_DIR PACKAGE_DATA_DIR" >&2; exit 2 ;;
esac

bin=$(cd "$bin" && pwd)
data=$(cd "$data" && pwd)
source_dir=$(cd "$(dirname "$0")/../.." && pwd)
export OMP_NUM_THREADS=1

for program in ir-dipole ir-response ir-spectrum \
    raman-polarizability raman-response raman-spectrum \
    sfg-response sfg-spectrum sfg-fresnel \
    power-response power-spectrum; do
    "$bin/$program" --help >/dev/null
done

for template in ir.json raman.json sfg.json power.json; do
    cmp "$source_dir/json_template/$template" "$data/json_template/$template"
done
for file in fresnel.json fresnel_factors/refractive_index_water_k.txt \
    fresnel_factors/refractive_index_water_n.txt; do
    cmp "$source_dir/src/sfg/$file" "$data/sfg/$file"
done

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
example="$source_dir/src/unittests/inputs"
config="$example/ir-quickstart.json"
"$bin/ir-dipole" "$example/bulk-water.xyz" "$config" > dipole.dat
"$bin/ir-response" dipole.dat "$config" > response.dat
"$bin/ir-spectrum" response.dat "$config" > spectrum.dat

check_table() {
    awk -v rows="$2" -v columns="$3" '
        NF != columns { exit 1 }
        {
            for (i = 1; i <= NF; i++)
                if ($i !~ /^[+-]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][+-]?[0-9]+)?$/)
                    exit 1
        }
        END { if (NR != rows) exit 1 }
    ' "$1" || {
        echo "$1 must have $2 rows and $3 finite numeric columns" >&2
        return 1
    }
}

check_table dipole.dat 10 4
check_table response.dat 4 2
check_table spectrum.dat 4 2
