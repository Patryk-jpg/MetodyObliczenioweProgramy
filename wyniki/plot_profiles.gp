set datafile separator ','
set terminal pngcairo size 1400,900 enhanced font 'Arial,16'
set output 'wyniki/profiles.png'
set grid
set xlabel 'wspolrzedna przestrzenna x [-]' offset 0,-0.5
set ylabel 'wartosc rozwiazania U(x,t) [-]' offset -1,0
set title 'Profile rozwiazania: punkty numeryczne i linie analityczne'
set key right top
set tics font 'Arial,14'
plot for [T in '0 0.1 0.25 0.5'] 'wyniki/profiles.csv' using 1:(abs($2-T)<1e-12?$3:1/0) title sprintf('num t=%s', T) with points, \
     for [T in '0 0.1 0.25 0.5'] 'wyniki/profiles.csv' using 1:(abs($2-T)<1e-12?$4:1/0) title sprintf('dokl t=%s', T) with lines
