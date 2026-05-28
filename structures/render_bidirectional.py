#!/usr/bin/env python3
"""
Render bidirectional gene protein structures with LOF/GOF mutation spheres
and domain-colored surfaces highlighting functional regions.
"""

import os
import math
os.environ['PYMOL_BATCH'] = '1'

import pymol
from pymol import cmd

OUTPUT_DIR = os.path.dirname(os.path.abspath(__file__))

# Paper colors: LOF=#e07b39 (orange), GOF=#2a9d8f (teal green)
LOF_COLOR = [0.878, 0.482, 0.224]
GOF_COLOR = [0.165, 0.616, 0.561]

# Domain surface colors - soft pastels that don't compete with mutation spheres
DOMAIN_COLORS = {
    # KCNJ11 domains
    'kcnj11_nterm':     [0.85, 0.85, 0.95],   # light blue - cytoplasmic N-term
    'kcnj11_tm':        [0.80, 0.90, 0.80],   # light green - transmembrane
    'kcnj11_pore':      [0.95, 0.85, 0.85],   # light pink - pore/selectivity filter
    'kcnj11_cterm':     [0.90, 0.88, 0.80],   # light yellow - cytoplasmic C-term (ATP-binding)
    # CASR domains
    'casr_vft':         [0.85, 0.85, 0.95],   # light blue - Venus flytrap
    'casr_linker':      [0.90, 0.90, 0.90],   # gray - linker
    'casr_cr':          [0.95, 0.85, 0.85],   # light pink - cysteine-rich
    'casr_7tm':         [0.80, 0.90, 0.80],   # light green - 7TM
    'casr_icd':         [0.90, 0.88, 0.80],   # light yellow - intracellular
    # HBB domains
    'hbb_heme':         [0.95, 0.85, 0.85],   # light pink - heme pocket
    'hbb_a1b2':         [0.80, 0.90, 0.80],   # light green - allosteric interface
    'hbb_a1b1':         [0.85, 0.85, 0.95],   # light blue - stable dimer interface
    'hbb_other':        [0.90, 0.90, 0.90],   # gray - rest
}

# Domain definitions per gene
GENES = {
    'KCNJ11': {
        'pdb': os.path.join(OUTPUT_DIR, 'KCNJ11.pdb'),
        'lof_positions': [27, 34, 62, 122, 136, 147, 187, 254, 289, 290],
        'gof_positions': [2, 3, 35, 42, 50, 52, 53, 59, 60, 166, 167, 170, 174,
                          179, 182, 201, 227, 233, 252, 282, 296, 301, 322, 330, 333, 334],
        'sphere_scale': 2.2,
        # Fig 1 key variants - rendered larger with black outline
        'highlight_variants': [
            {'pos': 290, 'label': 'V290M', 'type': 'LOF'},
            {'pos': 201, 'label': 'R201C', 'type': 'GOF'},
        ],
        'domains': [
            ('kcnj11_nterm', '1-65',   'N-terminal'),
            ('kcnj11_tm',    '66-92',  'TM1'),
            ('kcnj11_pore',  '93-142', 'Pore region'),
            ('kcnj11_tm',    '143-171','TM2'),
            ('kcnj11_cterm', '172-390','C-terminal\n(ATP-binding)'),
        ],
    },
    'CASR': {
        'pdb': os.path.join(OUTPUT_DIR, 'CASR.pdb'),
        'lof_positions': [55, 66, 90, 127, 143, 168, 172, 180, 185, 215, 217, 218,
                          220, 221, 227, 297, 325, 353, 395, 415, 417, 465, 509, 551,
                          553, 557, 559, 562, 582, 672, 680, 748, 795, 798, 802, 812, 830, 886],
        'gof_positions': [29, 47, 116, 125, 127, 128, 129, 131, 151, 191, 221,
                          604, 612, 616, 645, 681, 727, 773, 788, 806, 810, 811, 843, 844],
        'sphere_scale': 2.5,
        'domains': [
            ('casr_vft',    '20-324',  'Venus flytrap'),
            ('casr_linker', '325-541', 'Linker'),
            ('casr_cr',     '542-612', 'Cysteine-rich'),
            ('casr_7tm',    '613-854', '7-TM'),
            ('casr_icd',    '855-1078','Intracellular'),
        ],
    },
    'HBB': {
        'pdb': os.path.join(OUTPUT_DIR, 'HBB.pdb'),
        'lof_positions': [8, 9, 20, 24, 27, 28, 31, 33, 36, 43, 45, 46, 59, 61,
                          64, 67, 68, 69, 83, 86, 89, 93, 99, 107, 111, 115, 122,
                          125, 127, 128, 135],
        'gof_positions': [7, 21, 24, 37, 83, 90, 95, 98, 100, 101, 102, 104,
                          110, 141, 146, 147],
        'sphere_scale': 1.8,
        'domains': [
            ('hbb_heme',  '43+46+64+68+91+93+96+98', 'Heme pocket'),
            ('hbb_a1b2',  '37+40+41+43+44+97+98+99+100+101+102+105+145+146', 'Allosteric\ninterface'),
            ('hbb_a1b1',  '30+33+34+35+108+112+113+115+116+117+119+120+122+123+125+127+128+131', 'Dimer\ninterface'),
        ],
    },
}


def get_outermost_atom(residue_num):
    """Get the outermost heavy atom position for a residue."""
    stored = {'ca': None}
    cmd.iterate_state(1, f'prot and resi {residue_num} and name CA',
                      'stored["ca"] = (x, y, z)', space={'stored': stored})
    if stored['ca'] is None:
        return None
    ca = stored['ca']

    atoms = []
    cmd.iterate_state(1, f'prot and resi {residue_num} and not name N+C+O+H*',
                      'atoms.append((x, y, z))', space={'atoms': atoms})
    if not atoms:
        return ca

    best, best_dist = ca, 0
    for coord in atoms:
        dx, dy, dz = coord[0]-ca[0], coord[1]-ca[1], coord[2]-ca[2]
        dist = math.sqrt(dx*dx + dy*dy + dz*dz)
        if dist > best_dist:
            best_dist = dist
            best = coord

    dx, dy, dz = best[0]-ca[0], best[1]-ca[1], best[2]-ca[2]
    norm = math.sqrt(dx*dx + dy*dy + dz*dz)
    if norm > 0:
        dx, dy, dz = dx/norm, dy/norm, dz/norm
    return (best[0] + dx*2.0, best[1] + dy*2.0, best[2] + dz*2.0)


def render_gene(gene_name, gene_data):
    cmd.delete('all')
    cmd.load(gene_data['pdb'], 'prot')

    # Rendering settings
    cmd.set('ray_trace_mode', 0)
    cmd.set('antialias', 2)
    cmd.set('orthoscopic', 1)
    cmd.set('depth_cue', 0)
    cmd.set('ray_trace_fog', 0)
    cmd.set('specular', 0.15)
    cmd.set('ambient', 0.5)
    cmd.set('direct', 0.45)
    cmd.set('ray_shadows', 1)
    cmd.set('ray_shadow_decay_factor', 0.1)

    # Surface
    cmd.hide('everything')
    cmd.show('surface', 'prot')
    cmd.set('surface_quality', 2)

    # Default: light gray
    cmd.set_color('default_gray', [0.90, 0.90, 0.90])
    cmd.color('default_gray', 'prot')

    # Color domains
    for color_name, resi_str, label in gene_data['domains']:
        cmd.set_color(color_name, DOMAIN_COLORS[color_name])
        cmd.color(color_name, f'prot and resi {resi_str}')

    cmd.set('transparency', 0.0, 'prot')

    # Mutation spheres
    cmd.set_color('lof_col', LOF_COLOR)
    cmd.set_color('gof_col', GOF_COLOR)
    ss = gene_data['sphere_scale']

    for i, pos in enumerate(gene_data['lof_positions']):
        coord = get_outermost_atom(pos)
        if coord:
            name = f'lof_{i}'
            cmd.pseudoatom(name, pos=[coord[0], coord[1], coord[2]])
            cmd.show('spheres', name)
            cmd.color('lof_col', name)
            cmd.set('sphere_scale', ss, name)

    for i, pos in enumerate(gene_data['gof_positions']):
        coord = get_outermost_atom(pos)
        if coord:
            name = f'gof_{i}'
            cmd.pseudoatom(name, pos=[coord[0], coord[1], coord[2]])
            cmd.show('spheres', name)
            cmd.color('gof_col', name)
            cmd.set('sphere_scale', ss, name)

    # Highlighted variants - skip visual distinction, mentioned in caption instead
    highlights = gene_data.get('highlight_variants', [])
    highlight_coords = {}
    for hv in highlights:
        coord = get_outermost_atom(hv['pos'])
        if coord:
            highlight_coords[hv['label']] = coord

    # Camera
    cmd.orient('prot')
    # Rotate KCNJ11 to separate R201 and V290 visually (they differ mainly in Z)
    if gene_name == 'KCNJ11':
        cmd.rotate('y', 135)
        cmd.rotate('x', 15)
    cmd.zoom('all', buffer=30)
    cmd.bg_color('white')

    output_path = os.path.join(OUTPUT_DIR, f'{gene_name}_bidirectional.png')
    cmd.ray(1400, 1400)
    cmd.png(output_path, dpi=300)
    print(f"Saved: {output_path}")

    # Save highlight pixel coordinates for annotation in assembly
    if highlight_coords:
        import json
        # Get view matrix to project 3D -> 2D
        view = cmd.get_view()
        # view is: rotation(9), translation(3), clip(6)
        # For pixel coords, easier to use cmd.get_view and manual projection
        coord_file = os.path.join(OUTPUT_DIR, f'{gene_name}_highlights.json')
        with open(coord_file, 'w') as f:
            json.dump(highlight_coords, f)
        print(f"  Highlight coords saved: {coord_file}")


def main():
    pymol.finish_launching(['pymol', '-cq'])
    for gene_name, gene_data in GENES.items():
        print(f"Rendering {gene_name}...")
        render_gene(gene_name, gene_data)
    cmd.quit()
    print("Done.")


if __name__ == "__main__":
    main()
