# skrypt.gnuplot

# 1️⃣ ustawienia terminala do PNG
set terminal pngcairo size 800,600 enhanced font "Arial,14"

# 2️⃣ plik wyjściowy
set output "error_plot.png"

# 3️⃣ opisy osi
set xlabel "log10(x)" font ",16"
set ylabel "log10(|relative error|)" font ",16"

# 4️⃣ siatka dla lepszej czytelności
set grid

# 5️⃣ tytuł wykresu
set title "Wykres błędu względnego funkcji f(x)" font ",16"

# 6️⃣ wykres: kolumna 1 = log10(x), kolumna 2 = relative_error
plot "wyniki.txt" using 1:(log10($2)) with linespoints lw 2 pt 7 lc rgb "blue" title "relative error"

# 7️⃣ zakończenie pliku wyjściowego
set output