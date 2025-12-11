import numpy as np
from MDAnalysis import Universe
from MDAnalysis.analysis.distances import distance_array as get_dist
import sys
from groio import write_gro
from glob import glob
import sys

usage = '''python gentopol.py <gro file> <w> <PBC>[default:0] <k0>[default:10] <HiC matrix>[default: search in PWD]
Example:
python gentopol.py pol1.gro 0.2 1'''

if(len(sys.argv) < 2):
    print(usage)
    exit(0)

try:
    top = Universe(sys.argv[1], sys.argv[1])
except:
    print(f'ERROR: Could not load {sys.argv[1]}.')
    exit(0)

try:
    w = float(sys.argv[2])
except:
    print("ERROR: Could not read w value.")
    exit(0)

try:
    pbc = int(float(sys.argv[3]))
except:
    pbc = 0

try:
    k0 = float(sys.argv[4])
except:
    k0 = 10.0

try:
    mat = np.loadtxt(sys.argv[5])
    print(f'Loaded {sys.argv[5]} successfully.')
except:
    if(len(sys.argv) > 5):
       print(f'Could not load {sys.argv[5]}. Autodetection ON.')
    mats = glob("expt*.mat")
    if(len(mats) > 1):
        ch = 0
        print('Multiple experimental matrices found. Please select one.')
        print('0.\tExit')
        for i in range(len(mats)):
            print(f'{i+1}.\t{mats[i]}')
        ch = int(input('Enter your choice: '))
        if(ch == 0):
            print('Exiting...')
            exit(0)
        elif(ch > len(mats)):
            print('ERROR: Incorrect choice. Exiting.')
            exit(0)
    else:
        ch = 0

    try:
        mat = np.loadtxt(mats[0])
        print(f'Loaded {mats[ch]} successfully.')
    except:
        print(f'ERROR: Could not load {mats[ch]}. Exiting.')

try:
    labels = np.loadtxt('labels.txt')
except:
    print('ERROR: Could not load labels.txt. Exiting.')
    exit(0)

try:
    nBB = np.loadtxt('bonds.txt').shape[0]
except:
    print('ERROR: Could not load bonds.txt. Exiting.')
    exit(0)

if(pbc):
    print('Doubling box size and placing system at the center to enable PBC.')

## some parameters
nbeads = top.select_atoms('all').n_atoms
pos = top.select_atoms('all').positions*0.1
box = top.trajectory[0]._unitcell[:3]*0.1
newpos = []
res = 0.5 #kbp
newRes = int(5/res) 

sig = 0.464
factor = (res/newRes)**(1.0/3.0)
oldSig = 1.0

## generating topology and PSF
indices = np.linspace(1, nbeads, nbeads).astype('int')
topname = 'topol.top' #f"{(sys.argv[1]).split('.')[0]}" + '.top'
top = open(topname, 'w')
pol = open('pol.itp', 'w')

psf = open('str.psf', 'w')
psf.write("%d !NATOM\n"%(pos.shape[0]))

top.write("#include \"param.itp\"\n#include \"pol.itp\"\n#include \"polysome.itp\"\n")
top.write('#include "monomer30S.itp"\n#include "monomer50S.itp"\n\n')
pol.write("""[ moleculetype ]
POL1    0\n\n
[ atoms ]\n""")

resnames = Universe(sys.argv[1]).select_atoms('all').names
resids = Universe(sys.argv[1]).select_atoms('all').resids

for i in range(0, pos.shape[0]):
    pol.write(f'{i+1}\t{resnames[i]}\t{resids[i]}\tPOL1\t{resnames[i]}\t{i+1}\t{0:.4f}\n')
    psf.write("   %5d %4s 1    %3s  %4s   1     0.000000        0.0000           0\n"%(i+1,f"POL1",f"{resnames[i]}",f"{resnames[i]}"))

G = float(open(sys.argv[1], 'r').readline().split(' ')[-1][2:-1])
if(G > 1):
    I, J = np.loadtxt('bonds_fork.txt', dtype='int', comments='#', unpack=True)
else:
    I, J = np.loadtxt('bonds.txt', dtype='int', comments='#', unpack=True)

psf.write("%d !NBOND\n"%(int(I.shape[0])))
ctr = 0
pol.write('\n[ bonds ]\n')
# backbone + plectoneme bonds
k_adj = 300.0
for i, j in zip(I, J):
    pol.write(f'{i}\t{j}\t1\t{sig:.6f}\t{k_adj:.6f}\n')
    ctr+=1
    psf.write("%8d%8d"%(i,j))
    if ctr%4==0:
        psf.write("\n")

hicBeads = indices[indices<int(4.64e6/500)][::10] + 5

# HiC bonds
pol.write('\n#ifdef HIC\n')
pol.write(f"; HiC bonds at w={w:.2f}, k0={k0:.2f}\n")
pol.write('#include "hic.itp"\n')
pol.write('#endif\n')

# Position restraints
pol.write('\n#ifdef POSRES\n')
pol.write('; spherocylindrical position restraints\n')
pol.write('[ position_restraints ]\n')
for i in range(1, pos.shape[0]+1):
    if(pbc):
        pol.write("%d\t%d\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\n" %
                (i, 2, 6, 0.5*box[0], 600.0, box[2]-box[0], box[0], box[1], box[2]))
    else:
        pol.write("%d\t%d\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\n" %
                (i, 2, 6, 0.5*box[0], 600.0, box[2]-box[0], 0.5*box[0], 0.5*box[1], 0.5*box[2]))

pol.write('#endif\n')

first_line = open(sys.argv[1], 'r').readline()

# defining molecules
top.write(f'''\n[ system ]
{first_line}

[ molecules ]
POL1    1
;R70S    1292
;R30S    2102
;R50S    2102''')
top.close()
print(f'Succesfully written topology to {topname}.')



# import sys
# import re
# import numpy as np
# from pathlib import Path

# # Optional: MDAnalysis for reading the .gro and positions/box
# try:
#     import MDAnalysis as mda
# except ImportError as e:
#     print("[ERROR] MDAnalysis is required: pip install MDAnalysis")
#     raise

# def parse_args(argv):
#     usage = ("python gentopol.py <gro file> <w> <PBC>[default:0] <k0>[default:10] <HiC matrix>[default: search in PWD]\n"
#              "Example:\n"
#              "python gentopol.py pol_fork.gro 0.2 1")
#     if len(argv) < 2:
#         print(usage)
#         sys.exit(1)

#     gro = Path(argv[1])
#     if not gro.exists():
#         print(f"[ERROR] GRO file not found: {gro}")
#         sys.exit(1)

#     # w: width/Hi-C weighting parameter (kept for provenance; not used directly here)
#     w = float(argv[2]) if len(argv) >= 3 else 0.2

#     # PBC flag (0/1)
#     pbc = int(argv[3]) if len(argv) >= 4 else 0
#     pbc = 1 if pbc != 0 else 0

#     # k0: baseline spring constant for Hi-C bonds (just written to header for provenance)
#     k0 = float(argv[4]) if len(argv) >= 5 else 10.0

#     # Hi-C path (optional): we just include hic.itp if present; the actual generation is done elsewhere
#     hic_path = Path(argv[5]) if len(argv) >= 6 else None

#     return gro, w, pbc, k0, hic_path

# def read_universe(gro_path: Path):
#     # Load the GRO; we only need names/resids/positions and box
#     u = mda.Universe(str(gro_path))
#     pos = u.atoms.positions.copy()  # (N, 3) in Angstrom; MDAnalysis gives Å for GRO
#     # Convert to nm to be consistent with GMX topology parameter units (GROMACS uses nm)
#     pos *= 0.1
#     # Box lengths (nm) as a 3-vector
#     if u.trajectory.ts.dimensions is None:
#         box = np.array([0.0, 0.0, 0.0], dtype=float)
#     else:
#         Lx, Ly, Lz = u.trajectory.ts.dimensions[:3]
#         box = np.array([Lx, Ly, Lz], dtype=float) * 0.1  # Å -> nm
#     # Names / resids
#     names = np.array([a.name for a in u.atoms], dtype=object)
#     resids = np.array([a.resid for a in u.atoms], dtype=int)
#     resnames = np.array([a.resname for a in u.atoms], dtype=object)
#     return u, pos, box, names, resids, resnames

# def infer_G_from_gro_header(gro_path: Path):
#     """
#     The GRO first line in this project typically looks like:
#       "Chromsome at 500 bp with G=1.60"
#     We'll try to parse G for deciding bonds file (bonds_fork.txt if G>1 else bonds.txt).
#     """
#     header = Path(gro_path).read_text().splitlines()[0].strip()
#     m = re.search(r'G\s*=\s*([0-9.]+)', header)
#     if m:
#         try:
#             return float(m.group(1)), header
#         except ValueError:
#             pass
#     return 1.0, header  # default G=1.0 if not found

# def load_bonds(G: float):
#     """
#     Load backbone/plectoneme bonds: bonds_fork.txt if G > 1 else bonds.txt.
#     Files are expected to contain two integer columns (I, J), 1-based indices.
#     """
#     bonds_file = Path('bonds_fork.txt' if G > 1.0 else 'bonds.txt')
#     if not bonds_file.exists():
#         print(f"[ERROR] Required bonds file not found: {bonds_file.resolve()}")
#         sys.exit(1)
#     I, J = np.loadtxt(str(bonds_file), dtype=int, comments='#', unpack=True)
#     return I, J, bonds_file.name

# def write_pol_itp(out_path: Path,
#                   pos: np.ndarray,
#                   box: np.ndarray,
#                   names: np.ndarray,
#                   resids: np.ndarray,
#                   resnames: np.ndarray,
#                   bonds_I: np.ndarray,
#                   bonds_J: np.ndarray,
#                   w: float,
#                   k0: float,
#                   pbc: int):
#     """
#     Write the polymer topology file (pol.itp):
#     - [ moleculetype ]
#     - [ atoms ]
#     - [ bonds ] (computed with sigma ~ native distance)
#     - #ifdef HIC  -> include hic.itp
#     - #ifdef POSRES -> GMX2019-compatible flat-bottom restraints
#     """
#     N = pos.shape[0]
#     with out_path.open('w') as pol:
#         # Molecule type
#         pol.write("[ moleculetype ]\n")
#         pol.write("POL1    0\n\n")

#         # Atoms
#         pol.write("[ atoms ]\n")
#         # index, type(=atom name), resnr, resname, atomname, cgnr, charge
#         for i in range(N):
#             at_idx   = i + 1
#             at_name  = names[i]        # e.g., 'F', 'T', 'B' from the GRO atom name
#             resn     = "POL1"          # molecule/residue name for all beads
#             resnr    = 1               # single residue number (same as original style)
#             cgnr     = at_idx
#             charge   = 0.0
#             pol.write(f"{at_idx}\t{at_name}\t{resnr}\t{resn}\t{at_name}\t{cgnr}\t{charge:.4f}\n")

#         # Bonds
#         pol.write("\n[ bonds ]\n")
#         k_adj = 300.0  # same as the original script
#         # compute sigma from current positions
#         # (pos is nm; get native distances for the equilibrium length)
#         for i, j in zip(bonds_I, bonds_J):
#             pi = pos[i - 1]
#             pj = pos[j - 1]
#             sig = float(np.linalg.norm(pi - pj))
#             pol.write(f"{i}\t{j}\t1\t{sig:.6f}\t{k_adj:.6f}\n")

#         # Hi-C include (conditional)
#         pol.write("\n#ifdef HIC\n")
#         pol.write(f"; HiC bonds at w={w:.2f}, k0={k0:.2f}\n")
#         pol.write('#include "hic.itp"\n')
#         pol.write("#endif\n")

#         # GMX2019-compatible flat-bottom position restraints
#         pol.write("\n#ifdef POSRES\n")
#         pol.write("; flat-bottom position restraints for capsule-like confinement (GMX2019 format)\n")
#         pol.write("[ position_restraints ]\n")

#         # Geometry code: keep 6 (as in original script)
#         g = 6

#         # Safer radius that fits within cross-section: min(0.5*Lx, 0.5*Ly) - margin
#         rx = 0.5 * box[0]
#         ry = 0.5 * box[1]
#         margin = 0.3  # nm safety gap
#         r = min(rx, ry) - margin
#         if r <= 0:
#             r = min(rx, ry)  # fallback

#         # Stiffness (can stage externally if desired)
#         k = 600.0

#         for at_idx in range(1, N + 1):
#             pol.write(f"{at_idx}\t2\t{g}\t{r:.3f}\t{k:.3f}\n")

#         pol.write("#endif\n")

#     return out_path

# def write_topol_top(out_path: Path, gro_path: Path, hic_present: bool):
#     """
#     Write a minimal topol.top that matches the repository style.
#     - includes param.itp, pol.itp, polysome.itp, monomer30S.itp, monomer50S.itp
#     - [ system ] line uses the GRO header first line verbatim
#     - [ molecules ] with POL1 1; ribosomes commented for later insertion
#     """
#     # First line from .gro (kept as 'system' description)
#     header = gro_path.read_text().splitlines()[0]
#     with out_path.open('w') as top:
#         top.write('#include "param.itp"\n')
#         top.write('#include "pol.itp"\n')
#         top.write('#include "polysome.itp"\n')
#         top.write('#include "monomer30S.itp"\n')
#         top.write('#include "monomer50S.itp"\n\n')

#         top.write("[ system ]\n")
#         top.write(f"{header}\n\n")

#         top.write("[ molecules ]\n")
#         top.write("POL1    1\n")
#         top.write(";R70S    1292\n")
#         top.write(";R30S    2102\n")
#         top.write(";R50S    2102\n")

#     return out_path

# def main():
#     gro, w, pbc, k0, hic_path = parse_args(sys.argv)

#     # Load system
#     u, pos, box, names, resids, resnames = read_universe(gro)

#     # Decide which bonds file to use based on G inferred from header
#     G, header = infer_G_from_gro_header(gro)
#     I, J, bonds_name = load_bonds(G)
#     print(f"[INFO] Using bonds from {bonds_name} (G={G:.2f}).")
#     print(f"[INFO] System: {len(pos)} beads; box = {box[0]:.3f} x {box[1]:.3f} x {box[2]:.3f} nm")

#     # Write pol.itp (polymer topology)
#     pol_itp = Path("pol.itp")
#     write_pol_itp(pol_itp, pos, box, names, resids, resnames, I, J, w, k0, pbc)

#     # Write topol.top
#     top_path = Path("topol.top")
#     write_topol_top(top_path, gro, hic_present=Path("hic.itp").exists())

#     print(f"[OK] Written topology: {pol_itp.resolve()}")
#     print(f"[OK] Written top file: {top_path.resolve()}")
#     print("[HINT] Enable Hi-C or POSRES by defining -DHIC / -DPOSRES in your .mdp or grompp command.")

# if __name__ == "__main__":
#     main()
