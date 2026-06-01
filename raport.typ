#set document(title: "Równanie dyfuzji - metody Laasonena i Cranka-Nicolsona")
#set page(paper: "a4", margin: 2.2cm)
#set text(font: "New Computer Modern", size: 11pt, lang: "pl")
#set par(justify: true)
#set heading(numbering: "1.")
#set figure(numbering: "1.")

#align(center)[
  #text(size: 18pt, weight: "bold")[Rozwiązanie równania dyfuzji metodami pośrednimi]

  #v(0.5em)
  #text(size: 13pt)[Metoda Laasonena oraz metoda Cranka-Nicolsona]

  #v(1.2em)
  #text[Autor: #line(length: 5cm)]

  #text[Data: #datetime.today().display("[day].[month].[year]")]
]

#v(1em)

= Cel ćwiczenia

Celem projektu było numeryczne rozwiązanie jednowymiarowego równania dyfuzji

$ (partial U(x,t)) / (partial t) = D (partial^2 U(x,t)) / (partial x^2) $

dla $x in [0,1]$ oraz $t in [0, t_("max")]$, przy warunku początkowym

$ U(x,0) = sin(pi x) $

i warunkach brzegowych

$ U(0,t) = 0, quad U(1,t) = 0. $

Przyjęto parametry:

$ t_("max") = 0.5, quad D = 1. $

Rozwiązanie analityczne ma postać

$ U(x,t) = exp(-pi^2 D t) sin(pi x). $

Wyniki numeryczne porównano z rozwiązaniem analitycznym, wyznaczając błędy bezwzględne. Zaimplementowano dwa schematy czasowe: metodę Laasonena oraz metodę Cranka-Nicolsona. Dla każdego z nich układ równań liniowych rozwiązywano dwoma sposobami: przez dekompozycję LU macierzy pełnej oraz algorytmem Thomasa.

= Dyskretyzacja

Odcinek przestrzenny podzielono na $N$ przedziałów o długości

$ h = 1 / N. $

Krok czasowy dobrano tak, aby dla metod pośrednich parametr

$ lambda = (D Delta t) / h^2 $

był możliwie bliski wartości $1$. Ponadto liczba kroków czasu była dobierana tak, aby ostatni krok kończył się dokładnie w chwili $t_("max")$.

Warunki brzegowe są jednorodne, dlatego wartości w punktach $x=0$ oraz $x=1$ są znane i równe zero. W układzie równań występują tylko wartości w punktach wewnętrznych:

$ U_1, U_2, ..., U_(N-1). $

= Metoda Laasonena

W metodzie Laasonena pochodna przestrzenna jest liczona w nowym kroku czasu. Schemat ma postać:

$ (U_i^(n+1) - U_i^n) / Delta t
  = D (U_(i-1)^(n+1) - 2 U_i^(n+1) + U_(i+1)^(n+1)) / h^2. $

Po wprowadzeniu parametru $lambda$ otrzymuje się równanie:

$ -lambda U_(i-1)^(n+1)
  + (1 + 2 lambda) U_i^(n+1)
  - lambda U_(i+1)^(n+1)
  = U_i^n. $

Dla każdego kroku czasu powstaje więc układ

$ A U^(n+1) = U^n. $

Macierz $A$ jest trójdiagonalna. Na głównej przekątnej znajdują się wartości $1 + 2 lambda$, a na przekątnych sąsiednich wartości $-lambda$.

= Metoda Cranka-Nicolsona

Metoda Cranka-Nicolsona wykorzystuje średnią z przybliżenia pochodnej przestrzennej w starym i nowym kroku czasu:

$ (U_i^(n+1) - U_i^n) / Delta t
  = D / 2 (
    (U_(i-1)^(n+1) - 2 U_i^(n+1) + U_(i+1)^(n+1)) / h^2
    + (U_(i-1)^n - 2 U_i^n + U_(i+1)^n) / h^2
  ). $

Po przekształceniu:

$ -lambda / 2 U_(i-1)^(n+1)
  + (1 + lambda) U_i^(n+1)
  - lambda / 2 U_(i+1)^(n+1)
  =
  lambda / 2 U_(i-1)^n
  + (1 - lambda) U_i^n
  + lambda / 2 U_(i+1)^n. $

W tym przypadku również rozwiązywany jest układ liniowy, ale prawa strona nie jest samym wektorem wartości z poprzedniego kroku. Jest ona kombinacją wartości starego kroku w punkcie $i$ oraz w punktach sąsiednich.

= Rozwiązywanie układów równań

Układy równań liniowych rozwiązywano dwoma metodami.

== Dekompozycja LU macierzy pełnej

Macierz pełną rozkładano na czynniki $L$ oraz $U$. Zastosowano częściowy wybór elementu głównego. Wiersze macierzy nie są fizycznie zamieniane w pamięci; zamiast tego przechowywany jest wektor permutacji. Następnie dla każdego kroku czasu rozwiązywane są kolejno układy trójkątne:

$ L y = b, quad U x = y. $

Macierz układu nie zmienia się w czasie, dlatego rozkład LU jest wykonywany tylko raz dla danej siatki i danego schematu.

== Algorytm Thomasa

Ponieważ macierz po dyskretyzacji jest trójdiagonalna, można zastosować algorytm Thomasa, czyli wyspecjalizowaną wersję eliminacji Gaussa dla macierzy trójdiagonalnych. Wymaga on przechowywania tylko trzech przekątnych: dolnej, głównej i górnej. Dzięki temu ma znacznie mniejszy koszt obliczeniowy niż dekompozycja LU macierzy pełnej.

Dla macierzy pełnej klasyczna dekompozycja LU ma koszt rzędu $O(N^3)$, natomiast algorytm Thomasa dla układu trójdiagonalnego ma koszt $O(N)$. Z tego powodu jako najszybszy wariant do dokładniejszych wykresów wybrano metodę Cranka-Nicolsona rozwiązywaną algorytmem Thomasa.

= Zaimplementowane warianty

W programie obliczono cztery kombinacje:

- metoda Laasonena + dekompozycja LU macierzy pełnej,
- metoda Laasonena + algorytm Thomasa,
- metoda Cranka-Nicolsona + dekompozycja LU macierzy pełnej,
- metoda Cranka-Nicolsona + algorytm Thomasa.

Warianty z LU oraz Thomasem dają te same wyniki numeryczne, ponieważ rozwiązują ten sam układ równań. Różnica między nimi dotyczy głównie czasu obliczeń i sposobu reprezentacji macierzy.

= Wyniki

== Błąd końcowy w funkcji kroku przestrzennego

Na rysunku @fig-error-h pokazano maksymalną wartość błędu bezwzględnego w chwili $t_("max")$ w funkcji kroku przestrzennego $h$.

#figure(
  image("wyniki/error_vs_h.png", width: 90%),
  caption: [Maksymalny błąd bezwzględny dla $t_("max")$ w funkcji kroku przestrzennego $h$.],
) <fig-error-h>

Dla badanych siatek otrzymano wartości rzędu zbieżności bliskie $2$. W przypadku metody Cranka-Nicolsona jest to zgodne z oczekiwaniem, ponieważ metoda jest drugiego rzędu dokładności w czasie i przestrzeni. Metoda Laasonena jest formalnie pierwszego rzędu w czasie, ale w obliczeniach przyjęto $Delta t = O(h^2)$, ponieważ utrzymywano $lambda approx 1$. Wtedy składowa błędu czasowego $O(Delta t)$ zachowuje się jak $O(h^2)$, co wyjaśnia obserwowany rząd bliski drugiemu.

Tabela @tab-blad przedstawia wartości błędu końcowego odczytane bezpośrednio z pliku `error_vs_h.csv`.

#let error-rows = csv("wyniki/error_vs_h.csv").slice(1)

#figure(
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (left, left, center, center, center, center),
    table.header(
      [*Schemat*],
      [*Solver*],
      [*$N$*],
      [*$h$*],
      [*$lambda$*],
      [*$max |e|$ dla $t_("max")$*],
    ),
    ..error-rows.map(row => {
      let scheme = row.at(0)
      let solver = row.at(1)
      let n = row.at(2)
      let h = calc.round(float(row.at(3)), digits: 5)
      let lambda = calc.round(float(row.at(6)), digits: 4)
      let error = row.at(7)

      (
        [#scheme],
        [#solver],
        [#n],
        [#h],
        [#lambda],
        [#error],
      )
    }).flatten(),
  ),
  caption: [Maksymalny błąd bezwzględny dla $t_("max")$ w funkcji kroku przestrzennego $h$. Dane pochodzą z pliku `error_vs_h.csv`.],
) <tab-blad>

== Profile rozwiązania

Na rysunku @fig-profiles porównano rozwiązania numeryczne i analityczne dla kilku chwil z przedziału $[0, t_("max")]$. Rozwiązania numeryczne przedstawiono punktami, a rozwiązania analityczne liniami ciągłymi.

#figure(
  image("wyniki/profiles.png", width: 90%),
  caption: [Porównanie profili rozwiązania numerycznego i analitycznego dla wybranych chwil czasu.],
) <fig-profiles>

Zgodnie z rozwiązaniem analitycznym amplituda funkcji maleje w czasie wykładniczo. Wynika to z dyfuzyjnego wygładzania rozkładu początkowego oraz odpływu przez brzegi, na których utrzymywana jest wartość zerowa.

Punkty odpowiadające rozwiązaniu numerycznemu praktycznie pokrywają się z liniami rozwiązania analitycznego, przez co są miejscami nieodróżnialne gołym okiem. Potwierdza to dobrą zgodność metody numerycznej z rozwiązaniem dokładnym dla przyjętej siatki.

== Błąd w funkcji czasu

Na rysunku @fig-error-time przedstawiono maksymalny błąd bezwzględny w funkcji czasu dla wszystkich czterech wariantów obliczeń. Porównanie wykonano dla siatki $N=160$, aby również warianty z pełną dekompozycją LU mieściły się w rozsądnym czasie obliczeń.

#figure(
  image("wyniki/error_time.png", width: 90%),
  caption: [Maksymalny błąd bezwzględny w funkcji czasu.],
) <fig-error-time>

Zmiany błędu w czasie wynikają z dwóch efektów. Z jednej strony błąd dyskretyzacji kumuluje się wraz z wykonywaniem kolejnych kroków. Z drugiej strony samo rozwiązanie ulega silnemu tłumieniu wykładniczemu, więc dla większych czasów również skala możliwego błędu maleje.

Na wykresie widać również, że metoda Laasonena daje większy błąd niż metoda Cranka-Nicolsona. Wynika to z niższego rzędu dokładności w czasie: Laasonen jest metodą pierwszego rzędu względem $Delta t$, natomiast Crank-Nicolson jest metodą drugiego rzędu. Dla tego samego kroku czasowego błąd czasowy metody Laasonena jest więc większy, mimo że obie metody są stabilne dla przyjętej wartości $lambda$.

= Pliki wynikowe

Program zapisuje dane w katalogu `wyniki`:

- `error_vs_h.csv` - dane do wykresu błędu końcowego w funkcji kroku przestrzennego,
- `profiles.csv` - wartości numeryczne, analityczne i błędy dla wybranych chwil czasu,
- `error_time.csv` - maksymalny błąd bezwzględny w funkcji czasu dla czterech wariantów,
- `best_solution.csv` - rozwiązanie numeryczne, analityczne i błąd dla $t = t_("max")$,
- `plot_error_vs_h.gp`, `plot_profiles.gp`, `plot_error_time.gp` - skrypty programu gnuplot.

= Wnioski

Zaimplementowane metody pośrednie poprawnie rozwiązują zadanie dyfuzji z jednorodnymi warunkami brzegowymi. Wyniki uzyskane przy użyciu dekompozycji LU macierzy pełnej oraz algorytmu Thomasa są zgodne, co potwierdza poprawność obu sposobów rozwiązywania układów równań.

Metoda Cranka-Nicolsona daje mniejsze błędy niż metoda Laasonena dla tych samych kroków siatki, co wynika z jej wyższego rzędu dokładności w czasie. Algorytm Thomasa jest korzystniejszy obliczeniowo od pełnego LU, ponieważ wykorzystuje trójdiagonalną strukturę macierzy powstającej po dyskretyzacji równania.

= Kod programu

Poniżej zamieszczono wydruk programu. Komentarze w kodzie opisują kolejne etapy algorytmów: dobór siatki, budowę układów równań, dekompozycję LU, algorytm Thomasa, aktualizację rozwiązania w czasie oraz zapis wyników.

#text(size: 8pt)[
  #raw(read("main.cpp"), lang: "cpp", block: true)
]
