set datafile separator ','
set terminal pngcairo size 1400,900 enhanced font 'Arial,16'
set output 'wyniki/error_time.png'
set grid
set xlabel 'czas t [-]' offset 0,-0.5
set ylabel 'maksymalny blad bezwzgledny [-]' offset -1,0
set title 'Blad maksymalny w funkcji czasu'
set key right top
set tics font 'Arial,14'
plot 'wyniki/error_time.csv' using 1:2 every ::1 title 'Laasonen + LU' with lines lw 2, \
     'wyniki/error_time.csv' using 1:3 every 250::1 title 'Laasonen + Thomas' with points pt 7 ps 0.7, \
     'wyniki/error_time.csv' using 1:4 every ::1 title 'Crank-Nicolson + LU' with lines lw 2, \
     'wyniki/error_time.csv' using 1:5 every 250::1 title 'Crank-Nicolson + Thomas' with points pt 5 ps 0.8
