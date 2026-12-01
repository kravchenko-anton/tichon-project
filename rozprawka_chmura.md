# 1. Dynamiczna dystrybucja zasobów w chmurze obliczeniowej jako problem optymalizacji funkcji wielu zmiennych

**Autor:** Anton Kravchenko

## 1.1 Część A. Kontekst rzeczywisty i motywacja

### 1.1.1 1. Problem praktyczny – dlaczego statyczny przydział zasobów w chmurze nie działa

Współczesne usługi internetowe — od sklepów e-commerce i platform streamingowych po wyszukiwarki i interfejsy API — doświadczają silnie zmiennego obciążenia w ciągu doby. Natężenie napływających żądań $\lambda(t)$ w godzinach nocnych bywa 5–10 razy niższe niż w godzinach szczytu, a nagłe zdarzenia (np. kampanie promocyjne, premiery, tzw. *flash crowds*) potrafią w ciągu kilku minut podnieść ruch wielokrotnie powyżej średniej dziennej.

Tradycyjne podejście polega na **statycznym wymiarowaniu pod szczyt** (*static over-provisioning*): inżynier rezerwuje na stałe tyle mocy obliczeniowej (CPU) i pamięci operacyjnej (RAM), aby system przetrwał najgorszy przewidywany pik ruchu. Skutkiem jest ogromne marnotrawstwo zasobów poza szczytem (niskie wykorzystanie serwerów, wysokie koszty energii i chmury), a mimo to przy nieprzewidzianym skoku ruchu system nadal może przekroczyć dopuszczalny czas odpowiedzi (SLA, *Service Level Agreement*). Rozwiązaniem stosowanym przez dostawców chmury jest **dynamiczna dystrybucja zasobów (autoskalowanie)**, która na bieżąco dopasowuje przydzieloną moc obliczeniową i pamięć do aktualnego obciążenia.

### 1.1.2 2. Rzeczywisty przykład przemysłowy: Google Autopilot, Kubernetes i AWS

Problem ten nie jest abstrakcją teoretyczną — stanowi jeden z kluczowych wyzwań inżynieryjnych w największych chmurach świata:

- **Google Autopilot (Rzadca i in., EuroSys 2020):** produkcyjny system autoskalowania w klastrach Borg firmy Google (współtworzony przez naukowców z Uniwersytetu Warszawskiego i Google). Autopilot dynamicznie reguluje jednocześnie **dwa wymiary**: liczbę równoległych replik zadania (*skalowanie poziome*) oraz indywidualne limity CPU i pamięci RAM (*skalowanie pionowe*). Według opublikowanych danych produkcyjnych zadania zarządzane przez Autopilot odpowiadają za ponad **48%** zasobów całej floty Google, redukując średni niewykorzystany zapas zasobów (*slack*) z **46%** (przy konfiguracji ręcznej) do **23%**, a jednocześnie **10-krotnie** zmniejszając liczbę zadań poważnie dotkniętych błędami braku pamięci (OOM, *Out-of-Memory*).
- **Kubernetes (HPA + VPA) oraz chmury publiczne (AWS Fargate, GCP Cloud Run):** w architekturze mikroserwisów rozliczenia odbywają się niezależnie za przydzielone rdzenie vCPU oraz gigabajty RAM (np. w usłudze AWS Fargate relacja cenowa wynosi ok. 8:1, tj. ok. \$0,040 za vCPU-godzinę i ok. \$0,005 za GB-godzinę). Mechanizm **HPA** (*Horizontal Pod Autoscaler*) skaluje liczbę replik (moc obliczeniową), a **VPA** (*Vertical Pod Autoscaler*) dostosowuje przydział CPU i pamięci.
- **AWS Lambda Power Tuning (Casalboni):** otwarte narzędzie produkcyjne, które mierzy empirycznie zależność między przydzieloną pamięcią a czasem wykonania i kosztem funkcji bezserwerowej — pokazując w praktyce, że większa pamięć często skraca czas obliczeń na tyle silnie, iż całkowity koszt spada lub rośnie minimalnie.

### 1.1.3 3. Dwa niezależne parametry i konflikt kryteriów

Aby dobrze zrozumieć sedno matematyczne problemu, należy rozróżnić dwie powiązane, lecz odrębne warstwy:

1. **Dwie niezależne zmienne decyzyjne (przestrzeń zasobów):**
   - moc obliczeniowa $c > 0$ (np. liczba vCPU / replik przetwarzających) — wpływa bezpośrednio na przepustowość i czas oczekiwania w kolejce,
   - przydzielona pamięć operacyjna / pamięć podręczna $m > 0$ (w GB RAM) — redukuje liczbę kosztownych odwołań do dysku lub bazy danych (*cache misses*), obniżając czas pracy procesora potrzebny na obsłużenie pojedynczego żądania.
2. **Dwa sprzeczne kryteria jakości (przestrzeń celów):**
   - **czas odpowiedzi (latencja)** $T(c, m; \lambda)$ — użytkownik wymaga jak najszybszej reakcji systemu,
   - **koszt / ślad zasobowy** $K(c, m) = p_c c + p_m m$ — dostawca i operator chcą jak najefektywniejszego wykorzystania zasobów.

Zwiększanie $c$ oraz $m$ zmniejsza opóźnienie $T$, ale nieuchronnie zwiększa koszt $K$. Z kolei obcinanie $c$ lub $m$ obniża rachunek, lecz wydłuża kolejki i prowadzi do gwałtownego wzrostu czasu reakcji. **Nie istnieje więc jedna konfiguracja minimalizująca jednocześnie oba kryteria.** Zamiast jednego absolutnego optimum otrzymujemy rodzinę rozwiązań kompromisowych — **front Pareto** — a wybór konkretnego punktu roboczego sprowadza się do klasycznych zadań rachunku różniczkowego wielu zmiennych: wyznaczania **ekstremów bezwarunkowych** (gradient, hesjan) oraz **ekstremów warunkowych** (metoda mnożników Lagrange'a).

### 1.1.4 4. Najważniejsze fakty (podsumowanie)

1. **Złożoność algorytmiczna a funkcje chmurowe.** Autoskalery w chmurze nie podstawiają dosłownie symbolu $\mathcal{O}(n \log n)$ do sterownika. Złożoność czasowa i przestrzenna algorytmu (w szczególności kompromis czas–pamięć i krzywa trafień pamięci podręcznej) wyznacza kształt *funkcji wydajnościowych* opisujących zapotrzebowanie na CPU i RAM, które w środowisku wieloużytkownikowym łączą się z teorią kolejek.
2. **Dwa niezależne wymiary zasobów wymagają wspólnej optymalizacji 2D.** Skalowanie wyłącznie mocy obliczeniowej (klasyczne 1D HPA) przy źle dobranej pamięci RAM jest suboptymalne: zbyt mały cache wymusza masowe dokładanie drogich rdzeni vCPU, a zbyt duży marnuje RAM poza szczytem.
3. **Brak wspólnego minimum dwóch kryteriów.** Ponieważ czas odpowiedzi $T(c, m; \lambda)$ maleje wraz z zasobami, a koszt $K(c, m)$ rośnie, optymalność rozumiemy w sensie **Pareto**. Wybór punktu na froncie Pareto realizujemy przez minimalizację funkcji skalarnej $J(c,m) = \gamma T + K$ (badaną przez $\nabla J = \mathbf{0}$ i macierz Hessego) lub minimalizację kosztu przy ograniczeniu SLA $T(c, m; \lambda) \le T_{\max}$ (**mnożniki Lagrange'a**).
4. **Optymalne prawo skalowania jest inne dla CPU i dla RAM.** W naszym modelu przy wzroście natężenia ruchu $\lambda$ optymalna moc obliczeniowa $c^*(\lambda)$ rośnie w przybliżeniu liniowo z $\lambda$, natomiast optymalna pamięć $m^*(\lambda)$ rośnie podliniowo (jak $\sqrt{\lambda + 1/T_{\max}}$). Mnożnik Lagrange'a $\mu^* \propto 1/T_{\max}^2$ ma bezpośrednią interpretację ekonomiczną jako cena zaostrzenia SLA o 1 ms.

---

## 1.2 Część B. Aspekty informatyczne

### 1.2.1 1. Obciążenie jako sygnał zmienny w czasie i architektura zasobów

Rozważmy rzeczywisty mikroserwis chmurowy (np. usługę katalogu produktów w serwisie e-commerce z warstwą pamięci podręcznej w RAM, taką jak Redis lub pamięć lokalna procesu). Strumień napływających żądań opisuje nieujemna funkcja czasu $\lambda(t)$ [żądań/s, RPS]. W danej chwili $t$ zarządca zasobów przydziela usłudze parę dodatnich, niezależnych parametrów $(c, m)$:

- $c \in \mathbb{R}_+$ — przydzielona moc obliczeniowa w jednostkach vCPU (związana z liczbą równoległych replik i ich limitem CPU),
- $m \in \mathbb{R}_+$ — przydzielona pamięć operacyjna / cache w GB RAM.

Koszt godzinowy utrzymania konfiguracji $(c, m)$ w modelu chmurowym *pay-as-you-go* jest funkcją liniową obu zasobów:

$$K(c, m) = p_c \, c + p_m \, m$$

gdzie $p_c$ i $p_m$ oznaczają stawki jednostkowe (odpowiednio za vCPU-godzinę i GB-godzinę).

### 1.2.2 2. Złożoność czasowa, kolejkowanie i nieliniowy wzrost opóźnień

W informatyce teoretycznej czas wykonania pojedynczego zadania o rozmiarze danych $N$ opisuje złożoność czasowa (np. $\mathcal{O}(N \log N)$). W systemie chmurowym obsługującym równocześnie setki użytkowników całkowity czas reakcji $T$ składa się z dwóch części: **czasu samej obsługi** oraz **czasu oczekiwania w kolejce**.

Jeżeli pojedyncze żądanie wymaga $w(m)$ jednostek pracy CPU [vCPU·s], a klaster dysponuje mocą $c$ [vCPU], to efektywna szybkość obsługi (przepustowość) wynosi $\mu_{\text{srv}}(c, m) = \frac{c}{w(m)}$ [żądań/s]. Stopień wykorzystania zasobów obliczeniowych (utylizacja) definiuje się jako:

$$\rho(c, m; \lambda) = \frac{\lambda}{\mu_{\text{srv}}(c, m)} = \frac{\lambda \, w(m)}{c}$$

W klasycznym modelu kolejkowym **M/M/1 z dzieleniem procesora (M/G/1-PS)** (Harchol-Balter, 2013) średni czas odpowiedzi dla stabilnego systemu ($\rho < 1$) wynosi:

$$T(c, m; \lambda) = \frac{1}{\mu_{\text{srv}}(c, m) - \lambda} = \frac{w(m)}{c - \lambda \, w(m)}$$

Wzór ten ujawnia fundamentalną własność chmury: **czas odpowiedzi rośnie hiperbolicznie (nieliniowo), gdy wykorzystanie $\rho \to 1^-$**. System działający na 99% mocy CPU ma nie o 20% dłuższe, lecz wielokrotnie wyższe opóźnienia niż system działający na 80%. Dlatego „efektywne wykorzystanie zasobów” nigdy nie oznacza 100% utylizacji, lecz utrzymanie kontrolowanego zapasu mocy (*headroom*).

### 1.2.3 3. Złożoność przestrzenna i kompromis czas–pamięć (krzywa MRC)

Związek między pamięcią $m$ (złożonością przestrzenną) a kosztem czasowym przetwarzania $w(m)$ wynika z klasycznego w informatyce **kompromisu czas–pamięć** (*time–space tradeoff*). W usługach chmurowych manifestuje się on bezpośrednio poprzez **krzywą współczynnika chybionych odwołań pamięci podręcznej (MRC, *Miss-Ratio Curve*)** (Waldspurger i in., 2015):

- gdy żądane dane znajdują się w pamięci RAM (*cache hit*), obsługa wymaga jedynie minimalnej, nieredukowalnej pracy obliczeniowej $w_0$,
- gdy pamięć $m$ jest zbyt mała (*cache miss*), proces musi odczytywać dane z wolniejszej bazy lub ponownie wykonywać kosztowne obliczenia (np. sortowanie zewnętrzne, ponowne generowanie zapytań), co dodaje narzut czasowy proporcjonalny do odsetka chybień $p_{\text{miss}}(m)$.

Dla popularnych rozkładów dostępu (zbliżonych do prawa Zipfa) odsetek chybień w pamięci podręcznej dobrze przybliża malejące, wypukłe prawo potęgowe $p_{\text{miss}}(m) \propto m^{-\alpha}$ ($\alpha > 0$), co prowadzi do funkcji pracy CPU na żądanie:

$$w(m) = w_0 + \frac{a}{m^\alpha}, \qquad w_0 > 0,\; a > 0,\; \alpha > 0$$

W przypadku $\alpha = 1$ otrzymujemy klasyczną zależność hiperboliczną $w(m) = w_0 + \frac{a}{m}$ (bezpośredni odpowiednik prawa $T_{\text{extra}} \cdot S = \text{const}$). Pierwsza pochodna $w'(m) < 0$ oznacza, że dokładanie RAM przyspiesza przetwarzanie, natomiast druga pochodna $w''(m) > 0$ odzwierciedla **prawo malejących przychodów**: pierwszy gigabajt cache daje ogromny zysk, lecz powyżej pewnego progu kolejne gigabajty przynoszą coraz mniejszą poprawę.

### 1.2.4 4. Dynamiczne autoskalowanie w praktyce

Współczesne systemy chmurowe realizują dynamiczną dystrybucję zasobów na dwa sposoby:

1. **Skalowanie poziome (np. Kubernetes HPA):** dodaje lub usuwa identyczne repliki usługi proporcjonalnie do obciążenia (efektywnie zmieniając $c$). Zaletą jest brak restartu istniejących procesów; wadą — utrzymywanie stałej pamięci na kontener, co bez strojenia prowadzi do przewymiarowania lub niedowymiarowania RAM.
2. **Skalowanie pionowe i hybrydowe (np. Kubernetes VPA, Google Autopilot):** dobiera jednocześnie liczbę replik i rozmiar przydziału CPU/RAM na podstawie historycznych percentyli (np. $P_{95}$) i krzywych zużycia. Pozwala to dynamicznie poruszać się po całej dwuwymiarowej płaszczyźnie $(c, m)$.

### 1.2.5 5. Ważne zastrzeżenie – złożoność asymptotyczna a rzeczywistość produkcyjna

Model analityczny używany w tej pracy celowo wyodrębnia istotę konfliktu między czasem a zasobami, ale w rzeczywistych centrach danych występuje kilka zjawisk, których prosty wzór kolejkowy nie obejmuje w pełni:

- **Nieliniowość skalowania równoległego (prawo Amdahla i USL):** zgodnie z *Prawem Uniwersalnej Skalowalności* (USL, Gunther, 2007) efektywna przepustowość $c$ rdzeni jest ograniczona przez sekcje sekwencyjne ($\sigma$) oraz narzut spójności pamięci podręcznej między węzłami ($\kappa$): $C(c) = \frac{c}{1 + \sigma(c - 1) + \kappa c(c - 1)}$. Przy bardzo dużej liczbie węzłów wydajność może wręcz spadać (*retrograde scaling*).
- **Opóźnienie reakcji i „zimny start” (*cold start*):** uruchomienie nowej maszyny wirtualnej, kontenera lub rozgrzanie pamięci podręcznej trwa od kilku sekund do kilkunastu minut. Reaktywny autoskaler reaguje z opóźnieniem — dlatego systemy produkcyjne łączą optymalizację z prognozowaniem obciążenia i buforem bezpieczeństwa.
- **Dyskretyzacja i ogon rozkładu opóźnień:** w praktyce zasoby przydziela się w dyskretnych krokach (np. co 0,25 vCPU i 0,5 GB RAM), a umowy SLA częściej dotyczą 95. lub 99. percentyla opóźnień ($P_{95}$, $P_{99}$) niż samej wartości średniej $T$.

---

## 1.3 Część C. Podstawy matematyczne – ekstrema funkcji wielu zmiennych i optymalność Pareto

### 1.3.1 1. Model dwukryterialny i dziedzina stabilności

Dla ustalonego chwilowego natężenia obciążenia $\lambda > 0$ rozważamy dwa niezależne parametry decyzyjne $(c, m) \in \mathbb{R}_+^2$ w otwartej **dziedzinie stabilności kolejki**:

$$\Omega(\lambda) = \left\{(c, m) \in \mathbb{R}^2 : m > 0,\; c > \lambda \, w(m)\right\}$$

Ponieważ $w(m) = w_0 + a m^{-\alpha}$ jest funkcją wypukłą, epigraf $c > \lambda w(m)$ jest **zbiorem wypukłym**. Na zbiorze $\Omega(\lambda)$ chcemy jednocześnie minimalizować wektor dwóch sprzecznych funkcji celu:

$$\min_{(c, m) \in \Omega(\lambda)} \;\Big( T(c, m; \lambda),\; K(c, m) \Big), \qquad T(c, m; \lambda) = \frac{w(m)}{c - \lambda w(m)}, \qquad K(c, m) = p_c c + p_m m$$

Obliczmy pochodne cząstkowe obu funkcji (oznaczając skrótowo $u = w(m)$, $u' = w'(m) < 0$, $u'' = w''(m) > 0$ oraz $d = c - \lambda u > 0$):

$$\nabla T(c, m) = \begin{bmatrix} \dfrac{\partial T}{\partial c} \\[8pt] \dfrac{\partial T}{\partial m} \end{bmatrix} = \begin{bmatrix} -\dfrac{u}{d^2} \\[8pt] \dfrac{c \, u'}{d^2} \end{bmatrix}, \qquad \nabla K(c, m) = \begin{bmatrix} p_c \\[4pt] p_m \end{bmatrix}$$

Zauważmy, że na całej dziedzinie $\Omega(\lambda)$ zachodzą nierówności $\frac{\partial T}{\partial c} < 0$, $\frac{\partial T}{\partial m} < 0$, natomiast $\frac{\partial K}{\partial c} = p_c > 0$, $\frac{\partial K}{\partial m} = p_m > 0$. Oba gradienty mają przeciwne znaki w każdej współrzędnej — formalnie dowodzi to, że **żaden punkt $(c, m) \in \Omega(\lambda)$ nie minimalizuje jednocześnie $T$ i $K$**.

### 1.3.2 2. Ekstrema bezwarunkowe: gradient, macierz Hessego i kryterium Sylvestera

Aby wyznaczyć kompromisowe optimum jako ekstremum jednej funkcji dwóch zmiennych, wprowadzamy **skalaryzowaną funkcję celu** (łączny koszt chmury i kary za opóźnienie z wagą $\gamma > 0$):

$$J(c, m; \lambda, \gamma) = \gamma \, T(c, m; \lambda) + K(c, m) = \gamma \frac{w(m)}{c - \lambda w(m)} + p_c c + p_m m$$

**Warunek konieczny istnienia ekstremum lokalnego** w punkcie stacjonarnym $(c^*, m^*) \in \Omega(\lambda)$ wymaga zerowania się gradientu $\nabla J(c^*, m^*) = \mathbf{0}$:

$$\begin{cases}
\dfrac{\partial J}{\partial c} = -\gamma \dfrac{w(m)}{(c - \lambda w(m))^2} + p_c = 0 \\[10pt]
\dfrac{\partial J}{\partial m} = \gamma \dfrac{c \, w'(m)}{(c - \lambda w(m))^2} + p_m = 0
\end{cases}$$

Z pierwszego równania wyznaczamy natychmiast optymalną moc obliczeniową jako funkcję pamięci $m$:

$$c^*(m) = \underbrace{\lambda \, w(m)}_{\text{minimalna moc pod ruch}} + \underbrace{\sqrt{\frac{\gamma \, w(m)}{p_c}}}_{\text{bufor bezpieczeństwa}}$$

Postać drugiego składnika ($\propto \sqrt{w(m)}$) odpowiada słynnej w teorii kolejek regule pierwiastkowego doboru zasobów (*square-root staffing*). Podstawiając $(c - \lambda w(m))^2 = \frac{\gamma w(m)}{p_c}$ do drugiego równania, dostajemy równanie skalarne na $m^*$:

$$-w'(m^*) \left(\lambda + \sqrt{\frac{\gamma}{p_c \, w(m^*)}}\right) = \frac{p_m}{p_c}$$

**Warunek dostateczny (macierz Hessego i kryterium Sylvestera).** Ponieważ $K(c, m)$ jest funkcją liniową, macierz drugich pochodnych cząstkowych (hesjan) funkcji $J$ wynosi $H_J(c, m) = \gamma \, H_T(c, m)$, gdzie:

$$H_T(c, m) = \begin{bmatrix} T_{cc} & T_{cm} \\[4pt] T_{cm} & T_{mm} \end{bmatrix} = \frac{1}{d^3} \begin{bmatrix} 2u & -u'(c + \lambda u) \\[6pt] -u'(c + \lambda u) & c \, u'' d + 2\lambda c (u')^2 \end{bmatrix}$$

Sprawdźmy minory główne macierzy $H_T$ (**kryterium Sylvestera**):

1. Pierwszy minor główny:
   $$\Delta_1 = T_{cc} = \frac{2u}{d^3} > 0$$
2. Drugi minor główny (wyznacznik hesjanu):
   $$\Delta_2 = \det H_T = T_{cc} T_{mm} - T_{cm}^2 = \frac{2 c u u'' d + 4\lambda c u (u')^2 - (u')^2(c + \lambda u)^2}{d^6}$$
   Ponieważ $4\lambda c u - (c + \lambda u)^2 = -(c - \lambda u)^2 = -d^2$, licznik upraszcza się dokładnie do postaci:
   $$\Delta_2 = \frac{2 c u u'' - d (u')^2}{d^5}$$
   Dla $u(m) = w_0 + a m^{-\alpha}$ i $d = c - \lambda u < c$ zachodzi:
   $$2 c u u'' - d (u')^2 > c \left[2 u u'' - (u')^2\right] = c \left[2\alpha(\alpha+1) w_0 a m^{-\alpha-2} + \alpha(\alpha+2) a^2 m^{-2\alpha-2}\right] > 0$$

> **Kluczowe twierdzenie (ścisła wypukłość modelu):** Ponieważ $\Delta_1 > 0$ i $\Delta_2 > 0$ w **każdym** punkcie zbioru wypukłego $\Omega(\lambda)$, macierz Hessego $H_J(c, m)$ jest wszędzie dodatnio określona ($H_J \succ 0$). Funkcja $J(c, m)$ jest więc **ściśle wypukła**, co gwarantuje, że jedyny punkt stacjonarny $(\nabla J = \mathbf{0})$ jest **jedynym minimum globalnym** — w tym modelu nie występują minima lokalne pułapkowe ani punkty siodłowe.

### 1.3.3 3. Ekstrema warunkowe: metoda mnożników Lagrange'a i cena dualna SLA

W praktyce chmurowej zamiast dobierać abstrakcyjną wagę $\gamma$, operator określa twardy wymóg jakościowy SLA: **zminimalizować koszt $K(c, m)$ przy zachowaniu czasu odpowiedzi $T(c, m; \lambda) \le T_{\max}$**. Ponieważ $K$ rośnie, a $T$ maleje wraz z zasobami, ograniczenie w optimum jest aktywne ($T(c, m; \lambda) = T_{\max}$). Tworzymy funkcję Lagrange'a:

$$\mathcal{L}(c, m, \mu) = p_c c + p_m m + \mu \left(\frac{w(m)}{c - \lambda w(m)} - T_{\max}\right)$$

Warunek stacjonarności $\nabla_{c, m, \mu} \mathcal{L} = \mathbf{0}$ (geometrycznie: **współliniowość gradientów** $\nabla K = -\mu \nabla T$, czyli styczność prostej stałego kosztu do wypukłej krzywej ograniczenia SLA) daje układ:

$$\begin{cases}
p_c - \mu \dfrac{w(m)}{(c - \lambda w(m))^2} = 0 \\[10pt]
p_m + \mu \dfrac{c \, w'(m)}{(c - \lambda w(m))^2} = 0 \\[10pt]
\dfrac{w(m)}{c - \lambda w(m)} = T_{\max} \iff \dfrac{c}{w(m)} = \lambda + \dfrac{1}{T_{\max}}
\end{cases}$$

Eliminując mnożnik $\mu$ z pierwszych dwóch równań, otrzymujemy $-w'(m^*) \cdot \frac{c^*}{w(m^*)} = \frac{p_m}{p_c}$. Po podstawieniu $\frac{c^*}{w(m^*)} = \lambda + \frac{1}{T_{\max}}$ uzyskujemy **dokładne rozwiązanie analityczne w postaci zamkniętej**:

$$m^*_{\text{SLA}}(\lambda) = \left[\frac{\alpha \, a \, p_c}{p_m}\left(\lambda + \frac{1}{T_{\max}}\right)\right]^{\frac{1}{\alpha + 1}}, \qquad c^*_{\text{SLA}}(\lambda) = \left(\lambda + \frac{1}{T_{\max}}\right) w\big(m^*_{\text{SLA}}(\lambda)\big)$$

Dla $\alpha = 1$ widać natychmiast odmienną dynamikę obu zasobów: **pamięć $m^*(\lambda)$ skaluje się pierwiastkowo ($\propto \sqrt{\lambda + 1/T_{\max}}$)**, podczas gdy **moc obliczeniowa $c^*(\lambda)$ skaluje się w przybliżeniu liniowo z $\lambda$**.

Równie cenny jest sam **mnożnik Lagrange'a** $\mu^*$:

$$\mu^* = \frac{p_c \, w(m^*_{\text{SLA}})}{T_{\max}^2} = -\frac{\partial K^*}{\partial T_{\max}} > 0$$

Zgodnie z twierdzeniem o obwiedni $\mu^*$ jest **ceną dualną (shadow price) ograniczenia SLA** — określa dokładnie, o ile dolarów na godzinę wzrośnie minimalny rachunek chmurowy, jeśli zaostrzymy wymagany czas odpowiedzi $T_{\max}$ o jednostkę. Zależność $\mu^* \propto 1/T_{\max}^2$ wyjaśnia matematycznie, dlaczego obniżanie opóźnień z 50 ms do 30 ms jest relatywnie tanie, natomiast zejście z 15 ms do 5 ms powoduje lawinowy wzrost kosztów.

### 1.3.4 4. Optymalność w sensie Pareto i porównanie strategii alokacji

Punkt $(c^*, m^*) \in \Omega(\lambda)$ nazywamy **optymalnym w sensie Pareto** (niezdominowanym), jeśli nie istnieje żadna inna dopuszczalna konfiguracja $(c, m)$, która poprawiałaby przynajmniej jedno kryterium ($T$ lub $K$) bez pogorszenia drugiego (Ehrgott, 2005). Ze względu na ścisłą wypukłość $T$ i liniowość $K$, zbiór wszystkich rozwiązań zadań Lagrange'a dla $T_{\max} \in (0, \infty)$ pokrywa się dokładnie ze zbiorem rozwiązań skalaryzacji $\min J(c,m)$ dla $\gamma \in (0, \infty)$ (przy zależności $\gamma = \mu^*$) i tworzy gładki, wypukły **front Pareto**.

| Strategia / Metoda | Parametry decyzyjne | Narzędzie matematyczne | Rola w praktyce i ograniczenia |
| :--- | :--- | :--- | :--- |
| **Przydział statyczny (peak)** | stałe $(c_{\text{peak}}, m_{\text{peak}})$ | brak optymalizacji w czasie | prosty, ale generuje ok. 45–50% zmarnowanych zasobów (*slack*) poza szczytem |
| **Skalowanie 1D (HPA – tylko CPU)** | zmienne $c(t)$, stałe $m = m_0$ | ekstremum 1 zmiennej | standard w Kubernetes; przy zbyt małym RAM zmusza do przepłacania za CPU |
| **Skalaryzacja ważona ($\min J$)** | zmienne $(c, m)$ | $\nabla J = \mathbf{0}$, hesjan $H_J \succ 0$ | pełna równowaga koszt–opóźnienie; wymaga biznesowego doboru wagi $\gamma$ |
| **Mnożniki Lagrange'a (SLA)** | zmienne $(c, m)$ | $\nabla K = -\mu \nabla T$, $T = T_{\max}$ | gwarantuje twardy limit SLA przy najniższym możliwym koszcie i daje cenę dualną $\mu^*$ |
| **Front Pareto (wielokryterialna)** | rodzina $(c^*, m^*)$ | zbiór niezdominowany | ujawnia cały kompromis koszt–latencja i „punkt kolankowy” (*knee*) do decyzji architektonicznych |

---

## 1.4 Część D. Eksperyment w Pythonie

### 1.4.1 Cel i ograniczenia

Skrypt realizuje cztery etapy:

1. **Weryfikacja analizy wielu zmiennych:** dla reprezentatywnego obciążenia dziennego $\lambda_0 = 150\text{ RPS}$ wyznacza minimum bezwarunkowe funkcji $J(c, m)$ ($\gamma = 0{,}50\text{ USD/(h}\cdot\text{s)}$), sprawdza numerycznie zerowanie się gradientu $\|\nabla J\| \approx 0$ oraz dodatniość minorów Sylvestera ($\Delta_1 > 0, \Delta_2 > 0$).
2. **Mnożniki Lagrange'a i front Pareto:** porównuje dokładny wzór analityczny na $(c^*_{\text{SLA}}, m^*_{\text{SLA}}, \mu^*)$ dla $T_{\max} = 30\text{ ms}$ z niezależnym solverem numerycznym `scipy.optimize.minimize` (metoda SLSQP), wykreśla styczność izokosztu z krzywą SLA, front Pareto (wobec 2500 konfiguracji losowych) oraz krzywą ceny dualnej $\mu^*(T_{\max})$.
3. **Symulacja 24-godzinna z nagłym skokiem ruchu:** porównuje dobowy koszt czterech strategii alokacji — przydziału statycznego, skalowania 1D HPA (dla dwóch stałych wartości RAM: 6 GB i 32 GB) oraz dynamicznej optymalizacji 2D $(c^*(t), m^*(t))$ — dla realistycznego profilu dobowego z wieczornym pikiem promocyjnym o 20:00 ($\lambda \in [50, 397]\text{ RPS}$).
4. **Próba kontrolna (opóźnienie autoskalera):** sprawdza, jak zachowuje się reaktywny autoskaler z 15-minutowym opóźnieniem reakcji (*cold start / okno uśredniania*) i 5% marginesem bezpieczeństwa podczas gwałtownego skoku ruchu.

> **Zastrzeżenie.** Symulacja nie jest produkcyjnym kontrolerem Kubernetes. Model zakłada stacjonarną kolejkę M/M/1-PS w każdym 5-minutowym oknie, idealne liniowe skalowanie CPU (bez narzutu spójności USL) oraz ciągłe, natychmiastowe zmiany zasobów (z wyjątkiem celowej próby kontrolnej w panelu 9). Parametry cennika (\$0,040/vCPU-h, \$0,005/GB-h) odwzorowują proporcję 8:1 spotykaną w AWS Fargate / GKE Autopilot, a profil obciążenia jest syntetycznym modelem cyklu dobowego z pikiem promocyjnym.

```python
import numpy as np
from scipy.optimize import minimize
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

# ----------------------------- PARAMETRY -----------------------------
# Realistyczny model mikroserwisu API z pamięcią podręczną (cache):
#   w(m) = W0 + A / m^ALPHA  [vCPU * s / żądanie]
W0 = 0.012          # bazowa praca CPU przy trafieniu w cache (12 ms)
A_CACHE = 0.24      # współczynnik kary za chybienia cache (time-space tradeoff)
ALPHA = 1.0         # wykładnik krzywej MRC (dla ALPHA=1: klasyczne T*S ~ const)

# Stawki chmurowe (proporcja 8:1 zbliżona do AWS Fargate / GKE Autopilot)
P_C = 0.040         # USD / (vCPU * h)
P_M = 0.005         # USD / (GB RAM * h)

# Punkt odniesienia i cel SLA
LAMBDA_0 = 150.0    # typowe dzienne obciążenie [żądań/s]
T_SLA = 0.030       # wymagany średni czas odpowiedzi SLA: 30 ms (0.030 s)
GAMMA = 0.50        # waga opóźnienia w funkcji skalarnej J = GAMMA*T + K [USD/(h*s)]

CYAN, MAGENTA, AMBER, GREEN = "#00e5ff", "#ff2d95", "#ffb300", "#4ade80"
BG_DARK = "#0b0f1a"


# ----------------------------- MODEL MATEMATYCZNY -----------------------------
def work_per_req(m):
    """Praca CPU na jedno żądanie w(m) [vCPU*s] w funkcji pamięci RAM m [GB]."""
    return W0 + A_CACHE / (m ** ALPHA)


def work_deriv(m):
    """Pierwsza pochodna w'(m) < 0."""
    return -ALPHA * A_CACHE / (m ** (ALPHA + 1.0))


def work_deriv2(m):
    """Druga pochodna w''(m) > 0."""
    return ALPHA * (ALPHA + 1.0) * A_CACHE / (m ** (ALPHA + 2.0))


def latency(c, m, lam):
    """Średni czas odpowiedzi T(c, m; lam) [s] w modelu kolejkowym M/M/1-PS."""
    w = work_per_req(m)
    denom = c - lam * w
    return np.where(denom > 1e-9, w / denom, np.nan)


def cost_hourly(c, m):
    """Koszt godzinowy zasobów chmurowych K(c, m) [USD/h]."""
    return P_C * c + P_M * m


def objective_J(c, m, lam, gamma=GAMMA):
    """Skalaryzowana funkcja celu J(c, m) = gamma * T(c, m; lam) + K(c, m)."""
    return gamma * latency(c, m, lam) + cost_hourly(c, m)


def grad_and_hessian_J(c, m, lam, gamma=GAMMA):
    """Analityczny gradient i macierz Hessego funkcji J(c, m)."""
    w = work_per_req(m)
    wp = work_deriv(m)
    wpp = work_deriv2(m)
    d = c - lam * w

    Tc = -w / (d ** 2)
    Tm = (c * wp) / (d ** 2)

    Tcc = (2.0 * w) / (d ** 3)
    Tmm = (c * wpp * d + 2.0 * lam * c * (wp ** 2)) / (d ** 3)
    Tcm = -(wp * (c + lam * w)) / (d ** 3)

    grad = np.array([gamma * Tc + P_C, gamma * Tm + P_M])
    hess = gamma * np.array([[Tcc, Tcm], [Tcm, Tmm]])
    return grad, hess


def solve_lagrange_sla(lam, t_sla=T_SLA):
    """
    Dokładne rozwiązanie analityczne zadania z mnożnikami Lagrange'a:
        min K(c, m)  p.w.  T(c, m; lam) <= t_sla
    Zwraca (c*, m*, K*, mu*).
    """
    rate_eff = lam + 1.0 / t_sla
    m_star = ((ALPHA * A_CACHE * P_C / P_M) * rate_eff) ** (1.0 / (ALPHA + 1.0))
    w_star = work_per_req(m_star)
    c_star = rate_eff * w_star
    k_star = cost_hourly(c_star, m_star)
    mu_star = P_C * w_star / (t_sla ** 2)
    return c_star, m_star, k_star, mu_star


def solve_unconstrained_J(lam, gamma=GAMMA):
    """Numeryczne wyznaczenie minimum bezwarunkowego J(c, m) z weryfikacją analityczną."""
    c0, m0, _, _ = solve_lagrange_sla(lam, T_SLA)
    x0 = np.array([c0 * 1.25, m0])

    def fun(x):
        c, m = x
        if m <= 0.1 or c <= lam * work_per_req(m) + 1e-4:
            return 1e9
        return float(objective_J(c, m, lam, gamma))

    def jac(x):
        c, m = x
        if m <= 0.1 or c <= lam * work_per_req(m) + 1e-4:
            return np.array([0.0, 0.0])
        g, _ = grad_and_hessian_J(c, m, lam, gamma)
        return g

    res = minimize(fun, x0, jac=jac, method="BFGS", options={"gtol": 1e-11})
    return res.x[0], res.x[1], res.fun


# ----------------------------- OBLICZENIA -----------------------------
c_unc, m_unc, j_unc = solve_unconstrained_J(LAMBDA_0, GAMMA)
grad_unc, hess_unc = grad_and_hessian_J(c_unc, m_unc, LAMBDA_0, GAMMA)
delta1 = hess_unc[0, 0]
delta2 = np.linalg.det(hess_unc)
t_unc = float(latency(c_unc, m_unc, LAMBDA_0))
k_unc = float(cost_hourly(c_unc, m_unc))

c_sla, m_sla, k_sla, mu_sla = solve_lagrange_sla(LAMBDA_0, T_SLA)
res_slsqp = minimize(
    lambda x: cost_hourly(x[0], x[1]),
    x0=[c_sla * 1.3, m_sla * 1.2],
    bounds=[(0.5, 100.0), (0.5, 200.0)],
    constraints={
        "type": "ineq",
        "fun": lambda x: T_SLA - float(latency(x[0], x[1], LAMBDA_0))
        if x[0] > LAMBDA_0 * work_per_req(x[1]) + 1e-5 else -1e3,
    },
    method="SLSQP",
    options={"ftol": 1e-12},
)

t_grid = np.geomspace(0.005, 0.120, 200)
pareto_c, pareto_m, pareto_k, pareto_mu = solve_lagrange_sla(LAMBDA_0, t_grid)

rng = np.random.default_rng(42)
rand_m = rng.uniform(3.0, 45.0, 2500)
rand_c = rng.uniform(2.5, 15.0, 2500)
rand_t = latency(rand_c, rand_m, LAMBDA_0)
valid = np.isfinite(rand_t) & (rand_t <= 0.125)
rand_k = cost_hourly(rand_c[valid], rand_m[valid])
rand_t_ms = rand_t[valid] * 1000.0

hours = np.linspace(0, 24, 289)
dt_h = hours[1] - hours[0]
lam_trace = (
    145.0
    - 95.0 * np.cos(2 * np.pi * (hours - 3.5) / 24.0)
    + 35.0 * np.exp(-0.5 * ((hours - 13.0) / 2.2) ** 2)
    + 215.0 * np.exp(-0.5 * ((hours - 20.0) / 0.65) ** 2)
)
lam_trace = np.clip(lam_trace, 35.0, None)

c_2d, m_2d, k_2d, _ = solve_lagrange_sla(lam_trace, T_SLA)
t_2d = latency(c_2d, m_2d, lam_trace)

idx_peak = int(np.argmax(lam_trace))
c_stat = np.full_like(hours, c_2d[idx_peak])
m_stat = np.full_like(hours, m_2d[idx_peak])
k_stat = cost_hourly(c_stat, m_stat)

M_LOW, M_HIGH = 6.0, 32.0
c_hpa_low = (lam_trace + 1.0 / T_SLA) * work_per_req(M_LOW)
k_hpa_low = cost_hourly(c_hpa_low, M_LOW)
c_hpa_high = (lam_trace + 1.0 / T_SLA) * work_per_req(M_HIGH)
k_hpa_high = cost_hourly(c_hpa_high, M_HIGH)

daily_2d = float(np.trapezoid(k_2d, hours))
daily_stat = float(np.trapezoid(k_stat, hours))
daily_hpa_low = float(np.trapezoid(k_hpa_low, hours))
daily_hpa_high = float(np.trapezoid(k_hpa_high, hours))
slack_stat_cpu = float(np.mean((c_stat - c_2d) / c_stat)) * 100.0

# Kontrola realizmu: reaktywny autoskaler (opóźnienie 15 min + 5% bufor CPU)
lag_steps = 3
c_lag = 1.05 * np.concatenate([np.full(lag_steps, c_2d[0]), c_2d[:-lag_steps]])
m_lag = np.concatenate([np.full(lag_steps, m_2d[0]), m_2d[:-lag_steps]])
t_lag = latency(c_lag, m_lag, lam_trace)
t_lag_ms = np.where(np.isfinite(t_lag), np.minimum(t_lag * 1000.0, 250.0), 250.0)
sla_violations_min = int(np.sum(t_lag_ms > T_SLA * 1000.0) * (dt_h * 60))

print(f"=== 1. Ekstremum bezwarunkowe J(c, m) dla lambda={LAMBDA_0:.0f} RPS, gamma={GAMMA} ===")
print(f"c* = {c_unc:.4f} vCPU | m* = {m_unc:.4f} GB | T* = {t_unc*1000:.2f} ms | K* = ${k_unc:.4f}/h")
print(f"||grad J(c*, m*)|| = {np.linalg.norm(grad_unc):.2e}")
print(f"Kryterium Sylvestera: Delta_1 = {delta1:.5f} > 0 | Delta_2 = det(H) = {delta2:.7f} > 0 (MINIMUM GLOBALNE)")

print(f"\n=== 2. Ekstremum warunkowe (Lagrange) dla SLA T_max = {T_SLA*1000:.0f} ms ===")
print(f"Analitycznie: c* = {c_sla:.4f} vCPU | m* = {m_sla:.4f} GB | K* = ${k_sla:.4f}/h")
print(f"Numerycznie (SLSQP): c = {res_slsqp.x[0]:.4f} vCPU | m = {res_slsqp.x[1]:.4f} GB | błąd = {np.hypot(c_sla-res_slsqp.x[0], m_sla-res_slsqp.x[1]):.2e}")
print(f"Mnożnik Lagrange'a (cena dualna): mu* = ${mu_sla/1000:.5f}/(h*ms)  (${mu_sla:.3f}/(h*s))")
print(f"Wykorzystanie CPU w optimum: rho* = {LAMBDA_0 * work_per_req(m_sla) / c_sla:.1%}")

print(f"\n=== 3. Symulacja 24h (lambda: {lam_trace.min():.0f} -> {lam_trace.max():.0f} RPS) ===")
print(f"Statyczny przydział (peak): ${daily_stat:.2f}/dobę (średni niewykorzystany zapas CPU: {slack_stat_cpu:.1f}%)")
print(f"1D HPA (stały RAM = {M_LOW:.0f} GB): ${daily_hpa_low:.2f}/dobę (+{(daily_hpa_low/daily_2d - 1)*100:.1f}% vs 2D)")
print(f"1D HPA (stały RAM = {M_HIGH:.0f} GB): ${daily_hpa_high:.2f}/dobę (+{(daily_hpa_high/daily_2d - 1)*100:.1f}% vs 2D)")
print(f"Optymalizacja 2D (c*, m*):  ${daily_2d:.2f}/dobę (oszczędność {(1 - daily_2d/daily_stat)*100:.1f}% vs statyczny)")
print(f"Kontrola (opóźnienie 15 min + 5% bufor): naruszenie SLA przez {sla_violations_min} min/dobę, maks. T = {np.max(t_lag_ms):.1f} ms")
```

*(Pełny kod generujący 9-panelową wizualizację znajduje się w pliku roboczym [eksperyment_chmura.py](file:///home/antigravity/kravchenko-anton/tichon-project/eksperyment_chmura.py) oraz w notatniku [optymalizacja_zasobow_chmury.ipynb](file:///home/antigravity/kravchenko-anton/tichon-project/optymalizacja_zasobow_chmury.ipynb).)*

**Wynik uruchomienia eksperymentu:**

```text
=== 1. Ekstremum bezwarunkowe J(c, m) dla lambda=150 RPS, gamma=0.5 ===
c* = 4.3406 vCPU | m* = 18.1869 GB | T* = 44.90 ms | K* = $0.2646/h
||grad J(c*, m*)|| = 2.47e-12
Kryterium Sylvestera: Delta_1 = 0.14255 > 0 | Delta_2 = det(H) = 0.0000771 > 0 (MINIMUM GLOBALNE)

=== 2. Ekstremum warunkowe (Lagrange) dla SLA T_max = 30 ms ===
Analitycznie: c* = 4.5452 vCPU | m* = 18.7617 GB | K* = $0.2756/h
Numerycznie (SLSQP): c = 4.5452 vCPU | m = 18.7617 GB | błąd = 5.93e-07
Mnożnik Lagrange'a (cena dualna): mu* = $0.00110/(h*ms)  ($1.102/(h*s))
Wykorzystanie CPU w optimum: rho* = 81.8%

=== 3. Symulacja 24h (lambda: 50 -> 397 RPS) ===
Statyczny przydział (peak): $11.85/dobę (średni niewykorzystany zapas CPU: 45.2%)
1D HPA (stały RAM = 6 GB): $10.75/dobę (+55.8% vs 2D)
1D HPA (stały RAM = 32 GB): $7.60/dobę (+10.2% vs 2D)
Optymalizacja 2D (c*, m*):  $6.90/dobę (oszczędność 41.8% vs statyczny)
Kontrola (opóźnienie 15 min + 5% bufor): naruszenie SLA przez 70 min/dobę, maks. T = 168.9 ms
```

![Wyniki eksperymentu dynamicznej optymalizacji zasobów chmury](wynik_chmura.png)

### 1.4.2 Interpretacja wyników

1. **Zgodność analizy matematycznej z obliczeniami numerycznymi (panele 1–2).** W punkcie stacjonarnym funkcji skalarnej $J(c,m)$ norma gradientu wynosi $\|\nabla J\| = 2{,}47 \cdot 10^{-12}$, a oba minory główne macierzy Hessego są ściśle dodatnie ($\Delta_1 = 0{,}14255 > 0$, $\Delta_2 = 7{,}71 \cdot 10^{-5} > 0$), co potwierdza istnienie jedynego minimum globalnego. Dla zadania warunkowego z SLA = 30 ms zamknięty wzór z metody mnożników Lagrange'a ($c^* = 4{,}55\text{ vCPU}$, $m^* = 18{,}76\text{ GB}$) zgadza się z numeryczną optymalizacją SLSQP z dokładnością $5{,}93 \cdot 10^{-7}$, a optymalne wykorzystanie CPU wynosi **81,8%** (pozostałe ~18% to niezbędny zapas kolejkowy chroniący przed eksplozją opóźnień).
2. **Geometria frontu Pareto i eksplozja ceny dualnej (panele 4–5).** Spośród 2500 losowych konfiguracji $(c, m)$ niemal wszystkie leżą wyraźnie powyżej zielonej krzywej — są **zdominowane** (można jednocześnie zmniejszyć koszt i skrócić czas odpowiedzi). Zarówno rozwiązanie bezwarunkowe ($\gamma = 0{,}50$: 44,9 ms, \$0,265/h), jak i warunkowe SLA (30 ms, \$0,276/h) leżą dokładnie na froncie Pareto w okolicach jego „kolana”. Panel 5 pokazuje dramatyczną nieliniowość mnożnika Lagrange'a $\mu^* \propto 1/T_{\max}^2$: przy 30 ms skrócenie opóźnienia o 1 ms kosztuje zaledwie \$0,0011/h, lecz przy zejściu poniżej 10 ms koszt krańcowy rośnie o rząd wielkości.
3. **Przewaga wspólnej optymalizacji 2D nad skalowaniem statycznym i 1D HPA (panele 6–8).** Statyczny przydział pod wieczorny szczyt (397 RPS) kosztuje \$11,85/dobę i generuje **45,2% niewykorzystanego zapasu CPU** (*slack*) — wynik niemal identyczny z 46% zmierzonymi w klastrach produkcyjnych Google (Rzadca i in., 2020). Dynamiczna optymalizacja 2D obniża rachunek do **\$6,90/dobę (−41,8%)** przy stałym dotrzymaniu SLA = 30 ms. Co szczególnie pouczające, samo skalowanie CPU (1D HPA) przy niedowymiarowanej pamięci RAM (6 GB) kosztuje aż \$10,75/dobę (**+55,8%** względem 2D), ponieważ wysokie chybienia cache ($w(6) = 52{,}0\text{ ms}$) zmuszają autoskaler do dokładania bardzo drogich rdzeni vCPU.
4. **Próba kontrolna z opóźnieniem reakcji (panel 9).** Wprowadzenie realistycznego 15-minutowego opóźnienia autoskalera wraz z 5% buforem CPU pozwala bez problemu obsłużyć łagodny poranny wzrost ruchu, ale podczas gwałtownego skoku promocyjnego o 20:00 system wchodzi przejściowo w strefę przeciążenia: opóźnienie rośnie do **168,9 ms** (ponad 5,6× powyżej limitu SLA), a naruszenie SLA trwa łącznie **70 minut na dobę**. Pokazuje to dobitnie, dlaczego systemy klasy Google Autopilot łączą optymalizację zasobów z modelami predykcyjnymi.

---

## 1.5 Część E. Wnioski

1. **Dwa niezależne zasoby wymagają analizy wielowymiarowej.** Czas odpowiedzi $T(c, m; \lambda)$ i koszt $K(c, m)$ zależą w nieliniowy, sprzężony sposób zarówno od mocy obliczeniowej $c$ (czas/przepustowość), jak i pamięci $m$ (przestrzeń/cache). Optymalizowanie tylko jednego parametru (np. 1D HPA) z góry skazuje system na nieefektywność kosztową.
2. **Ekstrema funkcji wielu zmiennych mają bezpośredni sens inżynierski i ekonomiczny.** Warunek $\nabla J = \mathbf{0}$ oraz dodatnia określoność macierzy Hessego (kryterium Sylvestera) gwarantują jednoznaczność i stabilność rozwiązania globalnego. Metoda mnożników Lagrange'a nie tylko wyznacza najtańszą konfigurację spełniającą SLA, ale poprzez wartość mnożnika $\mu^*$ precyzyjnie wycenia koszt zaostrzenia wymagań czasowych.
3. **Brak jednego absolutnego optimum – rola frontu Pareto.** Konflikt między szybkością reakcji a kosztem zasobów oznacza, że matematyka nie narzuca jednego „najlepszego” punktu, lecz eliminuje nieskończenie wiele rozwiązań zdominowanych i sprowadza decyzję inżynierską do świadomego wyboru punktu na froncie Pareto (np. w jego punkcie kolankowym).
4. **Granice modelu analitycznego w produkcji.** Nawet idealnie wyznaczone ekstrema statyczne zawodzą przy nagłych pikach ruchu, jeśli nie uwzględni się bezwładności infrastruktury (czasu uruchamiania kontenerów i rozgrzewania pamięci podręcznej). Dlatego w realnej chmurze rachunek optymalizacyjny musi współdziałać z prognozowaniem obciążenia, kontrolowanym buforem mocy oraz metrykami ogona rozkładu ($P_{95}$, $P_{99}$).

---

## 1.6 Część F. Bibliografia

1. Rzadca, K., Findeisen, P., Swiderski, J., Zych, P., Broniek, P., Kusmierek, J., Nowak, P., Strack, B., Witusowski, P., Hand, S., Wilkes, J. (2020). *Autopilot: workload autoscaling at Google*. Proceedings of the Fifteenth European Conference on Computer Systems (EuroSys '20), ACM, 16:1–16:16.
2. Harchol-Balter, M. (2013). *Performance Modeling and Design of Computer Systems: Queueing Theory in Action*. Cambridge University Press.
3. Boyd, S., Vandenberghe, L. (2004). *Convex Optimization*. Cambridge University Press.
4. Ehrgott, M. (2005). *Multicriteria Optimization* (2nd ed.). Springer.
5. Waldspurger, C. A., Park, N., Garthwaite, A., Ahmad, I. (2015). *Efficient MRC Construction with SHARDS*. 13th USENIX Conference on File and Storage Technologies (FAST '15), 95–110.
6. Gunther, N. J. (2007). *Guerrilla Capacity Planning: A Tactical Approach to Planning for Highly Scalable Applications and Services*. Springer.
7. Casalboni, A. (2017–2024). *AWS Lambda Power Tuning*. Dokumentacja i repozytorium projektu: https://github.com/alexcasalboni/aws-lambda-power-tuning

---

## 1.7 Oświadczenie o wykorzystaniu narzędzi sztucznej inteligencji (AI)

Korzystałem z narzędzi AI do wyszukiwania literatury, weryfikacji przekształceń matematycznych oraz pomocy przy przygotowaniu kodu wizualizacji w języku Python. Treść merytoryczną opracowania, wyprowadzenia analityczne, wnioski i interpretację wyników zweryfikowałem samodzielnie w oparciu o źródła z bibliografii oraz niezależne obliczenia numeryczne. Narzędzia AI nie zostały użyte do bezkrytycznego wygenerowania pracy bez weryfikacji.
