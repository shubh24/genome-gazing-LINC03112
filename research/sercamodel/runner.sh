set -eu
export GMX_MAXBACKUP=-1
cd "$1"
gmx grompp -f ../min.mdp -c box.gro -r box.gro -p sys.top -o min.tpr > prep.log 2>&1
gmx mdrun -deffnm min -ntmpi 1 -ntomp 2 -pin off > minim.out 2>&1
gmx grompp -f ../eq.mdp -c min.gro -r box.gro -p sys.top -o eq.tpr > eqprep.log 2>&1
gmx mdrun -deffnm eq -ntmpi 1 -ntomp 2 -pin off > eq.out 2>&1
gmx grompp -f ../md.mdp -c eq.gro -r box.gro -p sys.top -o md.tpr > mdprep.log 2>&1
gmx mdrun -deffnm md -ntmpi 1 -ntomp 2 -pin off > md.out 2>&1
grep Performance md.out
