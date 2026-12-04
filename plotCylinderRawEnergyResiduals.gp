# Run: gnuplot plotCylinderRawEnergyResiduals.gp
# Windows: load 'plotCylinderRawEnergyResiduals.gp'
# Optional overrides: baseDirectory, outputFile, interactive.
# Typography, border, line styles and legend follow Test3_performance/compareToFVM.gp.
reset

isWindows = strstrt(GPVAL_SYSNAME, 'Windows') > 0
if (!exists('baseDirectory')) baseDirectory = isWindows ? 'C:/NAM/Works/DGFoam/CPCPaper_validation/Test3_performance_cylinder' : '/mnt/c/NAM/Works/DGFoam/CPCPaper_validation/Test3_performance_cylinder'
outputFile = 'residuals_raw_E_iterations.eps'
if (!exists('interactive')) interactive = isWindows

# Select the long DG p2 run matching its saved normalization state.
# The other two short DG p2 histories are separate trial runs.
dgP1 = baseDirectory . '/cylinder_Kn0_05_p1_noslip_med/postProcessing/dgResiduals/1.5015e-08/residuals_raw'
dgP2 = baseDirectory . '/cylinder_Kn0_05_p2_noslip_coarse/postProcessing/dgResiduals/8.76424e-09/residuals_raw'
fvm  = baseDirectory . '/RCF_Kn0_05_slip/postProcessing/myRhoCentralFoamResiduals/1.2e-11/residuals.dat'

set terminal postscript color eps enhanced font 'Times-Roman' 20
set output outputFile
set pointsize 1
set style line 1 lt 1 lw 3 pt 6 ps 0.1 lc rgb 'blue'
set style line 2 lt 2 lw 2 pt 2 ps 0.2 lc rgb 'black'
set style line 3 lt 3 lw 3 pt 2 ps 0.2 lc rgb 'red'
set border 31 ls 2 lw 2
set tics scale 1.0
unset mxtics
set mytics 2
unset label
unset arrow
unset grid
unset title
set key top right Right noreverse samplen 2 font 'Times-Roman,12'
set xlabel 'Iteration'
set ylabel 'Raw total-energy residual'
set logscale y 10
set format y '10^{%L}'
set format x '%.0f'
set autoscale y
set xrange [0:*]
set datafile commentschars '#'

# DG: one record per outer iteration, E_raw in column 5.
# FVM: explicit iteration in column 1, rhoE_raw in column 10.
# DG row numbers start at zero in gnuplot; add one for iteration numbering.
positive(v) = v > 0 ? v : 1/0
plot dgP1 using ($0+1):(positive($5)) with lines ls 1 dt 1 title 'DG p=1, medium', \
     dgP2 using ($0+1):(positive($5)) with lines ls 2 dt 2 title 'DG p=2, coarse', \
     fvm using 1:(positive($10)) with lines ls 3 dt 3 title 'FVM'
unset output
print 'EPS: ' . outputFile

if (interactive) {
    set terminal windows color enhanced font 'Times New Roman,20'
    set key font 'Times New Roman,12'
    set autoscale y
    set xrange [0:*]
    replot
}
