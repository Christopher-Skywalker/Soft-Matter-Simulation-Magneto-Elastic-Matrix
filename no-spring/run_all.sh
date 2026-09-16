#!/bin/zsh

scan_root=/Users/liyuchen/Desktop/magnetic_elatstic_lattice/without_spring/twenty_period_scan
source_root=/Users/liyuchen/Desktop/magnetic_elatstic_lattice/without_spring/fifteen_period_scan
data_file=/Users/liyuchen/Desktop/magnetic_elatstic_lattice/without_spring/periodic_frequency_scan/periodic.data

run_restart_case() {
    omega=$1
    restart_file=$2
    case_dir="$scan_root/Omega_$omega"
    [[ -f "$case_dir/COMPLETED" ]] && return
    cd "$case_dir" || return 1
    mpirun -np 4 lmp_mpi -in ../run_from_restart.in -log log.lammps -screen stdout.txt \
        -var restart_file "$restart_file" -var Omega "$omega" > launcher.txt 2>&1
    result=$?
    if [[ $result -eq 0 ]] && grep -q "Total wall time:" stdout.txt && ! grep -q "ERROR:" stdout.txt; then
        print "returncode=0" > COMPLETED
    else
        print "returncode=$result" > FAILED
    fi
}

run_data_case() {
    omega=$1
    case_dir="$scan_root/Omega_$omega"
    [[ -f "$case_dir/COMPLETED" ]] && return
    cd "$case_dir" || return 1
    mpirun -np 4 lmp_mpi -in ../run_from_data.in -log log.lammps -screen stdout.txt \
        -var data_file "$data_file" -var Omega "$omega" > launcher.txt 2>&1
    result=$?
    if [[ $result -eq 0 ]] && grep -q "Total wall time:" stdout.txt && ! grep -q "ERROR:" stdout.txt; then
        print "returncode=0" > COMPLETED
    else
        print "returncode=$result" > FAILED
    fi
}

run_restart_case 5 "$source_root/Omega_5/final.restart"
run_restart_case 2 "$source_root/Omega_2/restart.1"
run_restart_case 1 "$source_root/Omega_1/restart.2"
run_restart_case 0.7 "$source_root/Omega_0.7/restart.2"
run_restart_case 0.5 "$source_root/Omega_0.5/restart.1"
run_data_case 0.3
run_data_case 0.2

cd "$scan_root" || exit 1
if [[ -f Omega_0.2/COMPLETED && -f Omega_0.3/COMPLETED && -f Omega_0.5/COMPLETED && \
      -f Omega_0.7/COMPLETED && -f Omega_1/COMPLETED && -f Omega_2/COMPLETED && \
      -f Omega_5/COMPLETED ]]; then
    MPLCONFIGDIR=/tmp/mpl-twenty-period XDG_CACHE_HOME=/tmp python analyze.py > analysis_stdout.txt 2>&1
fi
touch SCAN_FINISHED
