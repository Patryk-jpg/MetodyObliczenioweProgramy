set datafile separator ','
set terminal pngcairo size 1400,900 enhanced font 'Arial,16'
set output 'wyniki/error_vs_h.png'
set logscale xy
set format x '10^{%T}'
set format y '10^{%T}'
set grid
set xlabel 'krok przestrzenny h [-]' offset 0,-0.5
set ylabel 'maksymalny blad bezwzgledny dla t_{max} [-]' offset -1,0
set title 'Blad koncowy w funkcji kroku przestrzennego'
set key left top
set tics font 'Arial,14'
plot 'wyniki/error_vs_h.csv' using (strcol(1) eq 'Laasonen' && strcol(2) eq 'LU pelne' ? $4 : 1/0):8 every ::1 title 'Laasonen + LU' with linespoints, \
     'wyniki/error_vs_h.csv' using (strcol(1) eq 'Laasonen' && strcol(2) eq 'Thomas' ? $4 : 1/0):8 every ::1 title 'Laasonen + Thomas' with points, \
     'wyniki/error_vs_h.csv' using (strcol(1) eq 'Crank-Nicolson' && strcol(2) eq 'LU pelne' ? $4 : 1/0):8 every ::1 title 'Crank-Nicolson + LU' with linespoints, \
     'wyniki/error_vs_h.csv' using (strcol(1) eq 'Crank-Nicolson' && strcol(2) eq 'Thomas' ? $4 : 1/0):8 every ::1 title 'Crank-Nicolson + Thomas' with points
