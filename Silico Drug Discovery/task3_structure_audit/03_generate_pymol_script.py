import os


def write_pymol_script(out_dir):
    pml_path = os.path.join(out_dir, "visualize_tp53_1tup.pml")

    pml_content = """# PyMOL Visualization Script for Human TP53 Core Domain (1TUP)
# Run in PyMOL via: @visualize_tp53_1tup.pml

reinitialize
bg_color white
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set ray_trace_mode, 1
set antialias, 2

# Load experimental crystal structure
load 1tup.pdb, tp53_1tup

# Show protein chains as cartoon and hide waters/heteroatoms initially
hide everything
show cartoon, polymer.protein
color gray80, polymer.protein

# Secondary structure coloring: alpha-helices = cyan, beta-sheets = magenta
select helices, polymer.protein and ss h
select sheets, polymer.protein and ss s
color cyan, helices
color magenta, sheets

# Key TP53 hotspot / core residues (within DNA-binding / functional core)
select hotspot_core, polymer.protein and resi 175+245+248+249+273+282
show sticks, hotspot_core
color yellow, hotspot_core
set stick_radius, 0.22, hotspot_core

# Nearby binding/interface cavity residues (within 5.0 A of hotspot_core)
select binding_pocket, (polymer.protein within 5.0 of hotspot_core) and not hotspot_core
show sticks, binding_pocket
color paleyellow, binding_pocket
set stick_radius, 0.14, binding_pocket

# Show DNA chain if present in 1TUP
select dna_chain, polymer.nucleic
show cartoon, dna_chain
color marine, dna_chain

# Orient and zoom to hotspot / binding pocket region
orient hotspot_core
zoom hotspot_core, 8

# Label hotspot residues
label hotspot_core and name CA, "%s-%s" % (resn, resi)
set label_size, 14
set label_color, black

# Save session and high-resolution ray-traced image
save tp53_1tup_pocket.pse
ray 1600, 1200
png tp53_1tup_binding_pocket.png, dpi=300
"""

    with open(pml_path, "w", encoding="utf-8") as f:
        f.write(pml_content.strip() + "\n")

    print(f"[OK] Generated PyMOL script: {pml_path}")


if __name__ == "__main__":
    script_dir = os.path.dirname(os.path.abspath(__file__))
    write_pymol_script(script_dir)
    