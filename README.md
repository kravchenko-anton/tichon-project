# Dynamiczna dystrybucja zasobów w chmurze obliczeniowej jako problem optymalizacji funkcji wielu zmiennych

**Autor:** Anton Kravchenko

Opracowanie akademickie i eksperyment obliczeniowy w języku Python analizujące dynamiczną alokację dwóch niezależnych zasobów chmury (**CPU** $c$ i **RAM / cache** $m$) w warunkach zmiennego obciążenia $\lambda(t)$ za pomocą rachunku różniczkowego wielu zmiennych (gradient, macierz Hessego, kryterium Sylvestera, metoda mnożników Lagrange'a) oraz optymalności w sensie Pareto.

## Zawartość repozytorium

- [`optymalizacja_zasobow_chmury.pdf`](optymalizacja_zasobow_chmury.pdf) — gotowa praca w formacie PDF (A4, 15 stron, pełne wzory, kod i wizualizacja).
- [`optymalizacja_zasobow_chmury.ipynb`](optymalizacja_zasobow_chmury.ipynb) — kompletny notatnik Jupyter z treścią rozprawki, kodem i wynikami.
- [`rozprawka_chmura.md`](rozprawka_chmura.md) — pełna treść opracowania w formacie Markdown.
- [`eksperyment_chmura.py`](eksperyment_chmura.py) — samodzielny skrypt Python (`numpy`, `scipy`, `matplotlib`) realizujący weryfikację analityczną, optymalizację numeryczną SLSQP/BFGS, symulację dobową i generację wykresu.
- [`wynik_chmura.png`](wynik_chmura.png) — 9-panelowa wizualizacja wyników eksperymentu.

## Uruchomienie eksperymentu

```bash
pip install numpy scipy matplotlib
python3 eksperyment_chmura.py
```

![Wyniki eksperymentu dynamicznej optymalizacji zasobów chmury](wynik_chmura.png)
