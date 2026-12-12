# PyMOL visualization script for Task 4: TP53 Docking & Pocket Audit
reinitialize
load receptor_chainA_clean.pdb, tp53_receptor_chainA
hide everything, all
show cartoon, tp53_receptor_chainA
color lightblue, tp53_receptor_chainA

# Highlight TP53 hotspot residues
select tp53_hotspots, tp53_receptor_chainA and resi 175+245+248+249+273+282
show sticks, tp53_hotspots
color salmon, tp53_hotspots

# Mark binding pocket centroid
pseudoatom pocket_center, pos=[61.540, 31.195, 61.254]
show spheres, pocket_center
set sphere_scale, 1.2, pocket_center
color tv_yellow, pocket_center

# Top ranked candidate: PhiKan083_like (Predicted Delta G = -3.33 kcal/mol)
zoom tp53_hotspots, 10
bg_color white
set ray_opaque_background, off
# Note: Top candidate in screening is PhiKan083_like (Grid size: 22.0x22.0x22.0 A)
