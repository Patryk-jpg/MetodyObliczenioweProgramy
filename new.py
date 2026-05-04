import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

def plot_errors(filename, title):
    df = pd.read_csv(filename)
    h = df['h']

    plt.figure(figsize=(10, 7))

    # Wybieramy przykładowe kolumny do analizy rzędu
    cols = ['2p_start', '3p_start', '2p_mid']
    labels = ['2-pkt Progresywna O(h)', '3-pkt Progresywna O(h^2)', '2-pkt Centralna O(h^2)']

    for col, label in zip(cols, labels):
        plt.loglog(h, df[col], marker='o', label=label)

        # Wyznaczanie rzędu dokładności (nachylenie w obszarze liniowym, np. h od 10^-1 do 10^-4)
        linear_mask = (h >= 1e-5) & (h <= 1e-1)
        if any(linear_mask):
            coeffs = np.polyfit(np.log10(h[linear_mask]), np.log10(df[col][linear_mask]), 1)
            print(f"[{title}] Rząd dla {label}: {coeffs[0]:.2f}")

    plt.xlabel('log10(h)')
    plt.ylabel('log10(|Błąd|)')
    plt.title(f'Błędy różnicowe vs krok sieci ({title})')
    plt.grid(True, which="both", ls="-", alpha=0.5)
    plt.legend()
    plt.show()

plot_errors('results_double.csv', 'Double Precision')
plot_errors('results_long_double.csv', 'Long Double Precision')