# this script automates the simulation protocol
# these are the steps required for simulation

#!/bin/bash

# set up conda for non-interactive shell and activate env
eval "$(conda shell.bash hook)"
conda activate bac_chrom

# defining executable paths
python="python"
gmx="/usr/local/gromacs/bin/gmx"

# 1. classification of chromosome regions into PARs and PFRs
echo "========================================================"
echo "classifying chromosome into PARs and PFRs"
$python rnaSeq_to_labels.py
echo "========================================================"


# 2. generation of the hyper-branched polymer topology
echo "========================================================"
echo "generating polymer topology"
# just run python build.py for usage. 1.5 for G value of chromosome
$python build.py labels_rnaSeq.txt 1.2  
# generating replication fork. 1.0 for w, width/sensitivity parameter determining spring constant
$python genRepFork.py pol.gro 1.0 
echo "========================================================"


# 3. generation of force-field files
echo "========================================================"
echo "generating force field files"
# pol.gro incase of an unreplicated chromosome and 
# pol_fork.gro if replication fork is present
$python gentopol.py pol_fork.gro 1.0 0 10.0
# 1.0 for w (same as previouse step); 1/0 for PBC; 10.0 for k0, base bond constant
echo "========================================================"


# 4. confining generated initial configuration in the capsule
# for this we will use nrg_min.mdp without Hi-C bonds.
echo "========================================================"
# convert old itp files to new format
$python fix_itp.py polysome.itp monomer30S.itp monomer50S.itp pol.itp --inplace
# use nrg_min_hicoff.mdp, with Hi-C bonds turned off
$ gmx grompp -f nrg_min_hicoff.mdp -c pol_fork.gro -r pol_fork.gro -p topol.top -o em1.tpr
# group cutoff used, can only use CPU 1 core
$ gmx mdrun -v -deffnm em1 -nt 1
echo "========================================================"


# 5. inserting ribosomes and polysomes
# nmol !can! be changed to adjust the number of particles
echo "========================================================"
$ gmx insert-molecules -f em1.gro -ci polysome.gro -nmol 1292 -o temp1.gro
$ gmx insert-molecules -f temp1.gro -ci monomer30S.gro -nmol 2102 -o temp2.gro
$ gmx insert-molecules -f temp2.gro -ci monomer50S.gro -nmol 2102 -o conf.gro
echo "========================================================"


# 6. energy minimization to remove any overlaps and confine
# any ribosome that falls outside the capsule
echo "========================================================"
sed -i "s/;//g" topol.top
$ gmx grompp -f nrg_min_hicoff.mdp -c conf.gro -r conf.gro -p topol.top -o em2.tpr
$ gmx mdrun -v -deffnm em2 -nt 1
echo "========================================================"


# 7. turn on Hi-C bonds and perform another minimization
echo "========================================================"
$ gmx grompp -f nrg_min_hicon.mdp -c em2.gro -r em2.gro -p topol.top -o em3.tpr
$ gmx mdrun -v -deffnm em3 -nt 1
# Tighter re-minimization
$ gmx grompp -f nrg_min_hicon_tight.mdp -c em3.gro -r em3.gro -p topol.top -o em3_tight.tpr
$ gmx mdrun -v -deffnm em3_tight -nt 1
echo "========================================================"


# 8. perform a short equiliration run
echo "========================================================"
$ gmx grompp -f prod_md_init.mdp -c em3_tight.gro -r em3_tight.gro -p topol.top -o md.tpr -maxwarn 1
$ gmx mdrun -v -deffnm md -nt 1 -nsteps 5000
echo "========================================================"


# 9. center system at the centre of an enlarged box so that PBC
# can be turned on without the particles ever crossing the PBC.
# Turning on PBC allows us to use parallelization of the simulation
echo "========================================================"
$ gmx editconf -f md.gro -o start.gro -box 24.62982 24.62982 89.4297 -c
echo "========================================================"


# 10. regenerate the topology so as to incorporate the PBC
# and adjust the position restrain centres. 
# use the .gro file obtained in step-9
echo "========================================================"
$python gentopol.py start.gro 1.0 1 
echo "========================================================"


# 12. perform another minimization so that no particle crosses PBC
echo "========================================================"
$python fix_itp.py pol.itp --inplace
# Filter Hi-C bonds so only PBC-safe ones remain
# (use the same GRO you will pass to grompp)
$python filter_hic.py \
    --gro start.gro \
    --hic-in hic.itp \
    --hic-out hic_bootstrap.itp \
    --abs-cut 6.0
# change hic bonds in pol.itp from hic.itp to hic_bootstrap.itp
sed -i 's/#include "hic.itp"/#include "hic_bootstrap.itp"/' pol.itp
# now build and run EM
$ gmx grompp -f nrg_min_gpu.mdp -c start.gro -r start.gro -p topol.top -o em.tpr -maxwarn 1
# on GPU
# $gmx mdrun -deffnm em -v -nb gpu -pin auto
# or CPU...
$ gmx mdrun -deffnm em -v -nb cpu -ntmpi 1 -ntomp 16 -pin auto
echo "========================================================"


# 13. perform molecular dynamics simulations
# with hic off in this step
# fold with hic bond (step12) MD without hic bonds
echo "========================================================"
$python filter_hic.py \
    --gro em.gro \
    --hic-in hic.itp \
    --hic-out hic_bootstrap.itp \
    --abs-cut 6.0
$ gmx grompp -f prod_md.mdp -c em.gro -r em.gro -p topol.top -o run.tpr -maxwarn 1
# on GPU
# $gmx mdrun -v -deffnm run -nt 1 -nb gpu -nsteps 10000
# or CPU...
$ gmx mdrun -v -deffnm run -ntmpi 1 -ntomp 16 -nb cpu -nsteps 2000000
echo "========================================================"




# ========================================================
# Post-processing of trajectory to extract chromosome structures
# ========================================================
# extract strucutre from trajectory at interval of 1000 steps
echo 0 |$ gmx trjconv -s run.tpr -f run.xtc -o conf_every1000.gro

# PBC + compact unit cell for all frames
echo 0 |$ gmx trjconv -s run.tpr -f conf_every1000.gro -o whole_every1000.gro -pbc mol -ur compact

# Center all frames in your chosen box
echo 0 0 |$ gmx trjconv -s run.tpr -f whole_every1000.gro -o cen_every1000.gro \
  -center -box 12.31491 12.31491 44.71485

# split into one file per frame
echo 0 |$ gmx trjconv -s run.tpr -f cen_every1000.gro -o cen_frame_.gro -sep

# Make a folder and move all frames into it
mkdir -p Structure
mv cen_frame_*.gro Structure/
rm Structure/cen_frame_[0-4].gro


# Run centering and folding on each frame
# chrom_in_box.gro --> chromosome only, folded into the box
# chrom_only.gro --> chromosome only, not folded
cd Structure
for g in cen_frame_*.gro; do
  base=${g%.gro}                      # e.g. cen_frame_0
  chrom_only=${base}_chrom_only.gro
  chrom_box=${base}_chrom_in_box.gro

  # extract chromosome
  python ../ExtractChrom.py "$g" "$chrom_only"

  # fold/wrap into box
  python ../wrap2box.py "$chrom_only" "$chrom_box" \
    "$(awk 'BEGIN{print 12.31491 * 0.9}')" \
    "$(awk 'BEGIN{print 44.71485 * 0.72}')" \
    "$(awk 'BEGIN{print 12.31491 * 0.9}')"

done
cd ..

# Create dataset
mkdir -p Dataset
mv Structure/*_chrom_in_box.gro Dataset/
python bead_hic_index.py Dataset/cen_frame_5_chrom_in_box.gro
# generate data strucure for Diffusion model training
cd Dataset
for f in *.gro; do
    python ../gro_hic_merge.py "$f" ../bead_to_hic_map.json "${f%.gro}_xyz_hic.tsv"
done

rm *.gro
for f in *.tsv; do
    tmp=${f#*_frame_}      # remove everything up to and including "frame_"
    n=${tmp%%_*}           # take the part before the next "_", e.g. "5"
    mv "$f" "chrom_${n}.tsv"
done

cd ..
rm *#



# # convert .gro to .pdb for visualization
# $ gmx editconf -f chrom_in_box.gro -o a1.pdb

