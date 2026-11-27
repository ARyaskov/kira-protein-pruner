"""Read atom identities and absolute positions through Gemmi."""

import json
import sys

import gemmi


def main() -> None:
    if gemmi.__version__ != "0.7.4":
        raise RuntimeError(f"Expected Gemmi 0.7.4, got {gemmi.__version__}")
    block = gemmi.cif.read_file(sys.argv[1]).sole_block()
    sites = block.find(
        "_atom_site.",
        [
            "label_asym_id",
            "label_seq_id",
            "auth_asym_id",
            "auth_seq_id",
            "pdbx_PDB_ins_code",
            "label_atom_id",
            "Cartn_x",
            "Cartn_y",
            "Cartn_z",
        ],
    )
    if len(sites) == 0:
        raise ValueError("Gemmi found no atom sites")
    result = []
    for site in sites:
        identity = [gemmi.cif.as_string(site[i]) for i in range(6)]
        xyz = [float(site[i]) for i in range(6, 9)]
        result.append([identity, xyz])
    json.dump(result, sys.stdout)


if __name__ == "__main__":
    main()
