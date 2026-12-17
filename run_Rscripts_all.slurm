#!/bin/bash
#SBATCH --job-name=microPipeline      
#SBATCH --account=campbell             # generally, set to either class, project, or your PIs last name
#SBATCH --partition=kamiak          # can use cas if that partition is available to you
#SBATCH --mail-user='marita.white@wsu.edu'  #please change to your own email!
#SBATCH --mail-type=END,FAIL               # options include BEGIN,END,FAIL many people remove END to reduce emails
#SBATCH --nodes=3
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=0-00:45:00     
#SBATCH --output=%x.o%j            # standard output file formatted: [jobname].o[jobid]
#SBATCH --error=%x.e%j             # error output file formatted: [jobname].e[jobid]

module load conda-env/micro.r45

Rscript average_pseudoreps_slurm.R -d 'its.ps.all.filtering.23roots.rds' && \

Rscript repeated_rarefaction_slurm.R -d 'its.averaged.over.sets.rds'

Rscript ALDEx2_slurm.R -d 'its.averaged.over.sets.rds' && \

Rscript heatmaps_ALDEx2_slurm.R -l 'Loc.its.root.aldex.txt' -t 'Tolerance-Parker.its.root.aldex.txt' -b 'Habit-both.its.root.aldex.txt' -s 'Habit-Spillman.its.root.aldex.txt' -p 'Habit-Parker.its.root.aldex.txt'