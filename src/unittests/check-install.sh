#!/bin/sh
set -eu

if [ "$#" -ne 1 ]; then
    echo "Usage: $0 INSTALL_PREFIX" >&2
    exit 2
fi

prefix=$(cd "$1" && pwd)
source_dir=$(cd "$(dirname "$0")/../.." && pwd)
data="$prefix/share/mb-spec"
export PATH="$prefix/bin:$PATH"
export OMP_NUM_THREADS=1

for program in mbspec-ir-dipole mbspec-ir-response mbspec-ir-spectrum \
    mbspec-raman-polarizability mbspec-raman-response mbspec-raman-spectrum \
    mbspec-sfg-response mbspec-sfg-spectrum mbspec-sfg-fresnel \
    mbspec-power-response mbspec-power-spectrum; do
    "$prefix/bin/$program" --help >/dev/null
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
mbspec-ir-dipole "$example/bulk-water.xyz" "$config" > dipole.dat
mbspec-ir-response dipole.dat "$config" > response.dat
mbspec-ir-spectrum response.dat "$config" > spectrum.dat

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
