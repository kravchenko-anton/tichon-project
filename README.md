# Dynamiczna dystrybucja zasobów w chmurze obliczeniowej jako problem optymalizacji funkcji wielu zmiennych

**Autor:** Anton Kravchenko

Opracowanie akademickie oraz eksperyment obliczeniowy w języku Python analizujące dynamiczną alokację mocy obliczeniowej CPU $c$ i pamięci operacyjnej RAM $m$ pod zmiennym obciążeniem $\lambda(t)$ z wykorzystaniem gradientu, macierzy Hessego, kryterium Sylvestera, metody mnożników Lagrange'a oraz optymalności w sensie Pareto.

## Zawartość repozytorium

- [`optymalizacja_zasobow_chmury.pdf`](optymalizacja_zasobow_chmury.pdf): gotowa praca w formacie PDF ze wzorami, pełnym kodem i wykresami.
- [`optymalizacja_zasobow_chmury.ipynb`](optymalizacja_zasobow_chmury.ipynb): kompletny notatnik Jupyter z treścią, kodem i wynikami.
- [`rozprawka_chmura.md`](rozprawka_chmura.md): pełna treść opracowania w formacie Markdown.
- [`eksperyment_chmura.py`](eksperyment_chmura.py): samodzielny skrypt Python wykonujący obliczenia analityczne, optymalizację numeryczną i symulację dobową.
- [`wykres_analiza_2d.png`](wykres_analiza_2d.png) oraz [`wykres_symulacja_24h.png`](wykres_symulacja_24h.png): wykresy z części matematycznej i symulacji dobowej.

## Uruchomienie eksperymentu

```bash
pip install numpy scipy matplotlib
python3 eksperyment_chmura.py
```

![Analiza matematyczna optymalizacji zasobów chmury](wykres_analiza_2d.png)

![Symulacja dobowa obciążenia i porównanie strategii](wykres_symulacja_24h.png)
