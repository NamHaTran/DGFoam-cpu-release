# Run: gnuplot plotCylinderRawResiduals.gp
# Windows: load 'plotCylinderRawResiduals.gp'
# Optional overrides: baseDirectory, interactive.
# Typography, border, line styles and legend follow Test3_performance/compareToFVM.gp.
reset

isWindows = strstrt(GPVAL_SYSNAME, 'Windows') > 0
if (!exists('baseDirectory')) baseDirectory = isWindows ? 'C:/NAM/Works/DGFoam/CPCPaper_validation/Test3_performance_cylinder' : '/mnt/c/NAM/Works/DGFoam/CPCPaper_validation/Test3_performance_cylinder'
if (!exists('interactive')) interactive = isWindows

# Re-scan on every load. Select the greatest numeric time, not modification time.
array residualRoots[3]
residualRoots[1] = baseDirectory . '/cylinder_Kn0_05_p1_noslip_med_run1/postProcessing/dgResiduals'
residualRoots[2] = baseDirectory . '/RCF_Kn0_05_slip/postProcessing/myRhoCentralFoamResiduals'
residualRoots[3] = baseDirectory . '/cylinder_Kn0_05_p1_noslip_med_run2/postProcessing/dgResiduals'
array residualNames[3] = ['residuals_raw', 'residuals.dat', 'residuals_raw']
array dataFiles[3]
do for [i=1:3] {
    if (isWindows) {
        timeDir = system(sprintf("powershell -NoProfile -Command \"(Get-ChildItem -LiteralPath '%s' -Directory | Where-Object { $_.Name -match '^[0-9.eE+-]+$' -and (Test-Path -LiteralPath ($_.FullName + '/%s') -PathType Leaf) } | Sort-Object {[double]::Parse($_.Name, [cultureinfo]::InvariantCulture)} | Select-Object -Last 1).Name\"", residualRoots[i], residualNames[i]))
    } else {
        timeDir = system(sprintf("find -H '%s' -mindepth 2 -maxdepth 2 -type f -name '%s' -printf '%%h\\n' | sed 's|.*/||' | sort -g | tail -n 1", residualRoots[i], residualNames[i]))
    }
    if (strlen(timeDir) == 0) {
        exit error sprintf('No %s found under %s', residualNames[i], residualRoots[i])
    }
    dataFiles[i] = residualRoots[i] . '/' . timeDir . '/' . residualNames[i]
    print 'Data: ' . dataFiles[i]
}
dgP1 = dataFiles[1]
fvm = dataFiles[2]
dgP1Run2 = dataFiles[3]

array quantities[4] = ['rho', 'rhoUx', 'rhoUy', 'E']
array quantityLabels[4] = ['{/Symbol r}', '{/Symbol r}u_x', '{/Symbol r}u_y', 'E']
# DG raw columns: rho=4, rhoUx=6, rhoUy=7, E=5.
# FVM raw columns: rho=6, rhoUx=7, rhoUy=8, rhoE=10.
array dgColumns[4] = [4, 6, 7, 5]
array fvmColumns[4] = [6, 7, 8, 10]
positive(v) = v > 0 ? v : 1/0

do for [q=1:4] {
    outputFile = sprintf('residuals_raw_%s_iterations.eps', quantities[q])
    set terminal postscript color eps enhanced font 'Times-Roman' 20
    set output outputFile
    set pointsize 1
    set style line 1 lt 1 lw 3 pt 6 ps 0.1 lc rgb 'blue'
    set style line 2 lt 2 lw 2 pt 2 ps 0.2 lc rgb 'black'
    set style line 3 lt 3 lw 3 pt 2 ps 0.2 lc rgb 'red'
    set style line 4 lt 1 lw 3 lc rgb '#009E73'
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
    set ylabel sprintf('Raw residual of %s', quantityLabels[q])
    set logscale y 10
    set format y '10^{%L}'
    set format x '%.0f'
    set autoscale y
    set xrange [0:*]
    set datafile commentschars '#'
    

    # One DG record per outer iteration; FVM records the iteration explicitly.
    plot dgP1 using ($0+1):(positive(column(dgColumns[q]))) with lines ls 1 dt 1 title 'DG p=1, medium, run1', \
         dgP1Run2 using ($0+1):(positive(column(dgColumns[q]))) with lines ls 4 dt 2 title 'DG p=1, medium, run2', \
         fvm using 1:(positive(column(fvmColumns[q]))) with lines ls 3 dt 3 title 'FVM'
    unset output
    print 'EPS: ' . outputFile

    if (interactive) {
        set terminal windows q color enhanced font 'Times New Roman,20'
        set key font 'Times New Roman,12'
        set autoscale y
        set xrange [0:*]
        replot
    }
}
