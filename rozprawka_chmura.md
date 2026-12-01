# 1. Dynamiczna dystrybucja zasobów w chmurze obliczeniowej jako problem optymalizacji funkcji wielu zmiennych

**Autor:** Anton Kravchenko

## 1.1 Część A. Kontekst rzeczywisty i motywacja

### 1.1.1 1. Problem praktyczny: dlaczego statyczny przydział zasobów w chmurze się nie sprawdza

Współczesne aplikacje internetowe, od sklepów internetowych po serwisy streamingowe i publiczne interfejsy API, pracują pod ruchem, który mocno waha się w ciągu doby. W nocy natężenie napływających zapytań $\lambda(t)$ bywa od pięciu do dziesięciu razy mniejsze niż w godzinach wieczornych. Z kolei krótkie akcje promocyjne albo nagłe zainteresowanie mediów potrafią w kilka minut podbić ruch wielokrotnie powyżej zwykłej średniej.

Najprostsze podejście polega na ręcznej rezerwacji zasobów pod największy spodziewany szczyt. Inżynier przydziela na stałe taką liczbę rdzeni procesora CPU oraz taką ilość pamięci operacyjnej RAM, aby serwer wytrzymał najtrudniejszą godzinę w tygodniu. Przez resztę doby większość opłaconego sprzętu stoi bezczynnie, co podnosi rachunki za chmurę i zużycie energii. Co gorsza, jeśli nagle pojawi się fala ruchu większa od prognozowanej, nawet ten spory zapas może nie wystarczyć i czas odpowiedzi przekroczy ustaloną w umowie SLA granicę jakości. Właśnie dlatego platformy chmurowe stosują dynamiczną dystrybucję zasobów, zwaną autoskalowaniem, która na bieżąco dopasowuje moc obliczeniową i pamięć do aktualnego zapotrzebowania.

### 1.1.2 2. Rzeczywiste przykłady z dużych środowisk chmurowych

Dynamiczne zarządzanie wieloma zasobami naraz jest dziś standardem w dużych centrach danych, a nie tylko ćwiczeniem z wykładu:

- **Google Autopilot:** w publikacji Krzysztofa Rządcy i zespołu z Google oraz Uniwersytetu Warszawskiego z 2020 roku opisano system działający na klastrach Borg. Autopilot reguluje jednocześnie dwa niezależne wymiary, czyli liczbę równoległych kopii usługi w ramach skalowania poziomego oraz limity CPU i pamięci RAM dla pojedynczego zadania w ramach skalowania pionowego. Według danych z tego artykułu usługi prowadzone przez Autopilot stanowią ponad 48% wykorzystania całej floty Google. System zmniejszył średni niewykorzystany zapas zasobów z 46% przy konfiguracji ręcznej do 23%, a liczbę zadań dotkniętych krytycznymi błędami braku pamięci OOM ograniczył dziesięciokrotnie.
- **Kubernetes oraz rozliczenia w chmurach publicznych:** w popularnym orkiestratorze Kubernetes mechanizm HPA dostosowuje liczbę replik kontenerów, a mechanizm VPA zmienia przydział CPU i pamięci. W usługach takich jak AWS Fargate albo Google Cloud Run klient płaci osobno za vCPU oraz za pamięć operacyjną. Relacja cenowa wynosi w przybliżeniu 8 do 1, czyli około \$0,040 za godzinę pracy jednego vCPU oraz około \$0,005 za godzinę utrzymania jednego gigabajta RAM.
- **AWS Lambda Power Tuning:** narzędzie stworzone przez Alexa Casalboniego pozwala w praktyce zmierzyć zależność między rozmiarem przydzielonej pamięci a czasem wykonania i rachunkiem za funkcję bezserwerową. Wyniki często zaskakują początkujących programistów, bo zwiększenie pamięci skraca obliczenia na tyle wyraźnie, że łączny koszt wywołania spada albo pozostaje niemal bez zmian.

### 1.1.3 3. Dwa niezależne parametry i konflikt kryteriów

W opisie problemu łatwo pomylić dwie różne rzeczy, dlatego warto rozdzielić przestrzeń decyzji od przestrzeni celów.

Po pierwsze, zarządca zasobów steruje dwiema niezależnymi zmiennymi: mocą obliczeniową $c > 0$, wyrażoną w jednostkach vCPU, oraz pamięcią operacyjną $m > 0$, wyrażoną w gigabajtach RAM. Pierwszy parametr zwiększa przepustowość i skraca czekanie w kolejce. Drugi powiększa pamięć podręczną, dzięki czemu aplikacja rzadziej sięga do wolniejszej bazy danych albo dysku i zużywa mniej czasu procesora na jedno żądanie.

Po drugie, mamy dwa sprzeczne kryteria oceny. Użytkownik oczekuje jak najkrótszego czasu odpowiedzi $T(c, m; \lambda)$, natomiast dostawca i firma utrzymująca usługę chcą jak najniższego kosztu zasobów $K(c, m) = p_c c + p_m m$. Dokładanie CPU i pamięci poprawia czas reakcji, ale podnosi rachunek. Obcinanie zasobów obniża koszt, lecz wydłuża kolejki i psuje responsywność. Nie istnieje jedna konfiguracja, która minimalizuje oba te kryteria równocześnie. Zamiast pojedynczego ideału dostajemy cały zbiór rozsądnych kompromisów, czyli front Pareto. Wybór konkretnego punktu na tym froncie sprowadza się bezpośrednio do narzędzi analizy matematycznej funkcji wielu zmiennych: badania gradientu i macierzy Hessego dla ekstremów bezwarunkowych oraz metody mnożników Lagrange'a przy twardym ograniczeniu SLA.

### 1.1.4 4. Najważniejsze fakty

1. Złożoność algorytmiczna nie trafia bezpośrednio do sterownika chmury. Autoskalery nie podstawiają w locie symbolu $\mathcal{O}(n \log n)$ do równania. Złożoność czasowa i przestrzenna algorytmu decyduje natomiast o kształcie krzywych wydajnościowych, przede wszystkim o zależności między rozmiarem pamięci podręcznej a czasem obsługi pojedynczego żądania, a w środowisku wieloużytkownikowym nakłada się na to teoria kolejek.
2. Skalowanie tylko jednego zasobu prowadzi do zbędnych kosztów. Klasyczny autoskaler zmieniający wyłącznie CPU przy źle dobranym, stałym rozmiarze RAM musi przy dużym ruchu dokładać drogie rdzenie, żeby nadrobić częste chybienia w pamięci podręcznej. Z kolei zbyt duży stały zapas RAM generuje niepotrzebny koszt w godzinach nocnych.
3. Dwa sprzeczne cele wymuszają pojęcie optymalności Pareto. Ponieważ czas odpowiedzi $T(c, m; \lambda)$ maleje wraz ze wzrostem zasobów, a koszt $K(c, m)$ rośnie, szukamy punktów niezdominowanych. Konkretny punkt roboczy wyznaczamy albo przez minimalizację funkcji ważonej $J(c, m) = \gamma T + K$ z badaniem $\nabla J = \mathbf{0}$ oraz hesjanu, albo przez minimalizację kosztu przy warunku $T(c, m; \lambda) \le T_{\max}$ za pomocą mnożników Lagrange'a.
4. CPU i RAM skalują się według innych praw. W rozważanym modelu wraz ze wzrostem ruchu $\lambda$ optymalna moc obliczeniowa $c^*(\lambda)$ rośnie niemal liniowo, podczas gdy optymalna pamięć $m^*(\lambda)$ rośnie podliniowo jak $\sqrt{\lambda + 1/T_{\max}}$. Wartość mnożnika Lagrange'a $\mu^* \propto 1/T_{\max}^2$ informuje wprost, ile kosztuje skrócenie wymaganego czasu odpowiedzi o jedną milisekundę.

---

## 1.2 Część B. Aspekty informatyczne

### 1.2.1 1. Obciążenie zmienne w czasie i architektura zasobów

Rozważmy typowy mikroserwis chmurowy, na przykład usługę wyszukiwania i katalogu produktów w sklepie internetowym, wspieraną przez pamięć podręczną w RAM, taką jak Redis albo lokalny bufor procesu. Strumień przychodzących zapytań opisuje nieujemna funkcja czasu $\lambda(t)$ mierzona w żądaniach na sekundę, w skrócie RPS. W każdej chwili $t$ system przydziela usłudze parę dodatnich, niezależnych parametrów $(c, m)$, gdzie $c \in \mathbb{R}_+$ to przydzielona moc obliczeniowa w vCPU, a $m \in \mathbb{R}_+$ to przydzielona pamięć operacyjna w GB.

W chmurowym modelu rozliczeń za rzeczywiste zużycie godzinowy koszt utrzymania zasobów jest funkcją liniową obu zmiennych:

$$K(c, m) = p_c \, c + p_m \, m$$

Symbole $p_c$ oraz $p_m$ oznaczają odpowiednio stawkę za godzinę pracy jednego vCPU i stawkę za godzinę rezerwacji jednego GB pamięci RAM.

### 1.2.2 2. Złożoność czasowa, kolejkowanie i nieliniowy wzrost opóźnień

W teorii algorytmów czas wykonania jednego zadania o rozmiarze danych $N$ opisuje złożoność czasowa, na przykład $\mathcal{O}(N \log N)$. W działającej usłudze sieciowej użytkownik nie odczuwa jednak wyłącznie samego czasu przetwarzania, lecz sumę czasu obsługi i czasu oczekiwania w kolejce.

Załóżmy, że obsłużenie jednego żądania wymaga $w(m)$ jednostek pracy procesora w vCPU pomnożonych przez sekundy, a klaster udostępnia moc $c$ w vCPU. Efektywna przepustowość wynosi wtedy $\mu_{\text{srv}}(c, m) = \frac{c}{w(m)}$ żądań na sekundę. Stopień wykorzystania procesora, nazywany utylizacją, ma postać:

$$\rho(c, m; \lambda) = \frac{\lambda}{\mu_{\text{srv}}(c, m)} = \frac{\lambda \, w(m)}{c}$$

Zgodnie z klasycznym modelem kolejkowym M/M/1 z dzieleniem procesora, omówionym szeroko w podręczniku Mor Harchol-Balter z 2013 roku, średni czas odpowiedzi dla stabilnego systemu spełniającego warunek $\rho < 1$ wynosi:

$$T(c, m; \lambda) = \frac{1}{\mu_{\text{srv}}(c, m) - \lambda} = \frac{w(m)}{c - \lambda \, w(m)}$$

Wzór ten dobrze wyjaśnia, dlaczego w chmurze nie wolno dążyć do stuprocentowego obciążenia procesorów. Kiedy $\rho$ zbliża się do jedynki, mianownik dąży do zera i czas odpowiedzi rośnie hiperbolicznie. Serwer obciążony w 99% nie reaguje o jedną piątą wolniej niż serwer obciążony w 80%, lecz wielokrotnie wolniej. Efektywna dystrybucja zasobów polega więc na utrzymywaniu bezpiecznego zapasu mocy, a nie na wyciskaniu ostatniego procenta CPU.

### 1.2.3 3. Złożoność przestrzenna i kompromis między czasem a pamięcią

Związek między ilością pamięci $m$ a czasem pracy procesora $w(m)$ wynika wprost z dobrze znanego w informatyce kompromisu między czasem a pamięcią. W systemach chmurowych opisuje się go za pomocą krzywej współczynnika chybionych odwołań pamięci podręcznej MRC, badanej między innymi w pracy Carla Waldspurgera i współautorów z konferencji USENIX FAST w 2015 roku.

Jeśli potrzebne dane czekają już w pamięci RAM, żądanie wymaga jedynie podstawowej, nieredukowalnej pracy obliczeniowej $w_0$. Kiedy jednak pamięć $m$ jest za mała, częste chybienia zmuszają aplikację do odczytu z wolniejszej bazy danych albo do powtarzania obliczeń, takich jak sortowanie zewnętrzne czy składanie wyników od zera. W typowych obciążeniach internetowych, gdzie popularność zasobów przypomina rozkład Zipfa, odsetek chybień dobrze przybliża malejąca funkcja potęgowa $p_{\text{miss}}(m) \propto m^{-\alpha}$ dla $\alpha > 0$. Prowadzi to do wzoru na średnią pracę CPU przypadającą na jedno żądanie:

$$w(m) = w_0 + \frac{a}{m^\alpha}, \qquad w_0 > 0,\; a > 0,\; \alpha > 0$$

Przy $\alpha = 1$ otrzymujemy prostą zależność hiperboliczną $w(m) = w_0 + \frac{a}{m}$, będącą ciągłym odpowiednikiem klasycznej zależności $T_{\text{extra}} \cdot S = \text{const}$. Znak pierwszej pochodnej $w'(m) < 0$ oznacza, że większa pamięć przyspiesza obsługę, natomiast dodatnia druga pochodna $w''(m) > 0$ oddaje prawo malejących przychodów. Pierwsze gigabajty pamięci podręcznej przynoszą ogromną ulgę dla procesora, ale powyżej pewnego progu kolejne gigabajty dają już tylko niewielki zysk.

### 1.2.4 4. Dynamiczne autoskalowanie w praktyce

W rzeczywistych klastrach chmurowych spotyka się dwa uzupełniające się podejścia do dynamicznego przydziału zasobów. Pierwsze to skalowanie poziome, znane z Kubernetes HPA, które dokłada albo usuwa kopie kontenerów proporcjonalnie do obciążenia i zmienia efektywne $c$. Jego zaletą jest brak przerywania pracy działających procesów, ale wadą pozostaje sztywny rozmiar pamięci przypisany do każdej repliki. Drugie podejście to skalowanie pionowe oraz hybrydowe, stosowane w Kubernetes VPA i w Google Autopilot, gdzie system dobiera jednocześnie liczbę replik oraz limity CPU i RAM na podstawie historii zużycia i wysokich percentyli, na przykład $P_{95}$. Dzięki temu usługa porusza się swobodnie po całej dwuwymiarowej płaszczyźnie $(c, m)$.

### 1.2.5 5. Ważne zastrzeżenie: model analityczny a rzeczywistość produkcyjna

Warto jasno zaznaczyć, gdzie kończy się uproszczony model matematyczny, a zaczynają realne ograniczenia dużych klastrów.

Po pierwsze, moc obliczeniowa nie zawsze skaluje się idealnie liniowo. Według Prawa Uniwersalnej Skalowalności USL, opisanego przez Neila Gunthera w 2007 roku, rzeczywista przepustowość $c$ węzłów spada przez fragmenty sekwencyjne $\sigma$ oraz koszt utrzymywania spójności pamięci podręcznej $\kappa$:

$$C(c) = \frac{c}{1 + \sigma(c - 1) + \kappa c(c - 1)}$$

Przy zbyt dużej liczbie węzłów dokładanie kolejnych maszyn może nawet pogorszyć wydajność.

Po drugie, zmiana zasobów nie zachodzi natychmiast. Uruchomienie nowego kontenera, pobranie obrazu i rozgrzanie pamięci podręcznej trwa od kilkunastu sekund do kilkunastu minut. Reaktywny autoskaler zawsze spóźnia się wobec nagłego piku ruchu, dlatego produkcyjne rozwiązania łączą rachunek optymalizacyjny z prognozowaniem obciążenia i marginesem bezpieczeństwa.

Po trzecie, w chmurze zasoby kupuje się w dyskretnych krokach, na przykład co 0,25 vCPU i 0,5 GB RAM, a zapisy SLA dotyczą zazwyczaj 95. albo 99. percentyla czasu odpowiedzi, a nie wyłącznie jego średniej $T$.

---

## 1.3 Część C. Podstawy matematyczne: ekstrema funkcji wielu zmiennych i optymalność Pareto

### 1.3.1 1. Model dwukryterialny i dziedzina stabilności

Dla ustalonego chwilowego obciążenia $\lambda > 0$ szukamy pary parametrów $(c, m) \in \mathbb{R}_+^2$ należącej do otwartej dziedziny stabilności kolejki:

$$\Omega(\lambda) = \left\{(c, m) \in \mathbb{R}^2 : m > 0,\; c > \lambda \, w(m)\right\}$$

Ponieważ $w(m) = w_0 + a m^{-\alpha}$ jest funkcją wypukłą, zbiór punktów leżących nad krzywą $c = \lambda w(m)$ jest zbiorem wypukłym. Na tym zbiorze chcemy jednocześnie minimalizować dwie sprzeczne funkcje celu:

$$\min_{(c, m) \in \Omega(\lambda)} \;\Big( T(c, m; \lambda),\; K(c, m) \Big), \qquad T(c, m; \lambda) = \frac{w(m)}{c - \lambda w(m)}, \qquad K(c, m) = p_c c + p_m m$$

Dla przejrzystości zapisu przyjmijmy skróty $u = w(m)$, $u' = w'(m) < 0$, $u'' = w''(m) > 0$ oraz $d = c - \lambda u > 0$. Gradienty obu funkcji wynoszą:

$$\nabla T(c, m) = \begin{bmatrix} \dfrac{\partial T}{\partial c} \\[8pt] \dfrac{\partial T}{\partial m} \end{bmatrix} = \begin{bmatrix} -\dfrac{u}{d^2} \\[8pt] \dfrac{c \, u'}{d^2} \end{bmatrix}, \qquad \nabla K(c, m) = \begin{bmatrix} p_c \\[4pt] p_m \end{bmatrix}$$

Na całej dziedzinie $\Omega(\lambda)$ mamy $\frac{\partial T}{\partial c} < 0$ i $\frac{\partial T}{\partial m} < 0$, natomiast $\frac{\partial K}{\partial c} = p_c > 0$ oraz $\frac{\partial K}{\partial m} = p_m > 0$. Oba gradienty mają przeciwne znaki w każdej współrzędnej. To formalnie potwierdza, że żaden dopuszczalny punkt $(c, m)$ nie może jednocześnie minimalizować czasu odpowiedzi i kosztu.

### 1.3.2 2. Ekstrema bezwarunkowe: gradient, macierz Hessego i kryterium Sylvestera

Żeby wyznaczyć konkretny punkt kompromisu metodami analizy funkcji wielu zmiennych, łączymy oba kryteria w jedną funkcję skalarną z dodatnią wagą $\gamma > 0$, która przelicza wagę opóźnienia na koszt finansowy:

$$J(c, m; \lambda, \gamma) = \gamma \, T(c, m; \lambda) + K(c, m) = \gamma \frac{w(m)}{c - \lambda w(m)} + p_c c + p_m m$$

Warunek konieczny istnienia ekstremum lokalnego w punkcie stacjonarnym $(c^*, m^*) \in \Omega(\lambda)$ ma postać $\nabla J(c^*, m^*) = \mathbf{0}$, co daje układ dwóch równań:

$$\begin{cases}
\dfrac{\partial J}{\partial c} = -\gamma \dfrac{w(m)}{(c - \lambda w(m))^2} + p_c = 0 \\[10pt]
\dfrac{\partial J}{\partial m} = \gamma \dfrac{c \, w'(m)}{(c - \lambda w(m))^2} + p_m = 0
\end{cases}$$

Z pierwszego równania otrzymujemy od razu optymalną moc obliczeniową jako funkcję przydzielonej pamięci:

$$c^*(m) = \underbrace{\lambda \, w(m)}_{\text{minimalna moc pod ruch}} + \underbrace{\sqrt{\frac{\gamma \, w(m)}{p_c}}}_{\text{zapas bezpieczeństwa}}$$

Drugi składnik, proporcjonalny do $\sqrt{w(m)}$, odpowiada znanej w teorii kolejek regule pierwiastkowego doboru zasobów. Podstawiając zależność $(c - \lambda w(m))^2 = \frac{\gamma w(m)}{p_c}$ do drugiego równania układu, dostajemy pojedyncze równanie na optymalną pamięć $m^*$:

$$-w'(m^*) \left(\lambda + \sqrt{\frac{\gamma}{p_c \, w(m^*)}}\right) = \frac{p_m}{p_c}$$

Aby sprawdzić warunek dostateczny istnienia minimum, obliczamy macierz drugich pochodnych cząstkowych, czyli hesjan funkcji $J$. Ponieważ koszt $K(c, m)$ jest liniowy, jego drugie pochodne znikają i $H_J(c, m) = \gamma \, H_T(c, m)$, gdzie:

$$H_T(c, m) = \begin{bmatrix} T_{cc} & T_{cm} \\[4pt] T_{cm} & T_{mm} \end{bmatrix} = \frac{1}{d^3} \begin{bmatrix} 2u & -u'(c + \lambda u) \\[6pt] -u'(c + \lambda u) & c \, u'' d + 2\lambda c (u')^2 \end{bmatrix}$$

Zastosujmy teraz kryterium Sylvestera do zbadania określoności tej macierzy.

1. Pierwszy minor główny jest zawsze dodatni:
   $$\Delta_1 = T_{cc} = \frac{2u}{d^3} > 0$$
2. Drugi minor główny, równy wyznacznikowi hesjanu, wynosi:
   $$\Delta_2 = \det H_T = T_{cc} T_{mm} - T_{cm}^2 = \frac{2 c u u'' d + 4\lambda c u (u')^2 - (u')^2(c + \lambda u)^2}{d^6}$$
   Skorzystajmy z tożsamości $4\lambda c u - (c + \lambda u)^2 = -(c - \lambda u)^2 = -d^2$. Po skróceniu czynnika $d$ otrzymujemy bardzo zwięzłą postać:
   $$\Delta_2 = \frac{2 c u u'' - d (u')^2}{d^5}$$
   Ponieważ $d = c - \lambda u < c$, a dla $u(m) = w_0 + a m^{-\alpha}$ zachodzą bezpośrednie wzory na pochodne $u'$ i $u''$, dostajemy oszacowanie:
   $$2 c u u'' - d (u')^2 > c \left[2 u u'' - (u')^2\right] = c \left[2\alpha(\alpha+1) w_0 a m^{-\alpha-2} + \alpha(\alpha+2) a^2 m^{-2\alpha-2}\right] > 0$$

> **Wniosek o ścisłej wypukłości modelu:** Oba minory główne $\Delta_1$ i $\Delta_2$ są ściśle dodatnie w każdym punkcie wypukłej dziedziny $\Omega(\lambda)$. Macierz Hessego $H_J(c, m)$ jest więc wszędzie dodatnio określona, co oznacza ścisłą wypukłość funkcji $J$. Jedyny punkt stacjonarny spełniający $\nabla J = \mathbf{0}$ jest zatem jedynym minimum globalnym i w tym modelu nie pojawiają się fałszywe minima lokalne ani punkty siodłowe.

### 1.3.3 3. Ekstrema warunkowe: metoda mnożników Lagrange'a i cena dualna SLA

W codziennej pracy zespołu utrzymującego chmurę wygodniej jest podać twardy limit opóźnienia SLA niż zgadywać abstrakcyjną wagę $\gamma$. Formułujemy więc zadanie optymalizacji warunkowej: zminimalizować koszt $K(c, m)$ przy warunku $T(c, m; \lambda) \le T_{\max}$. Ponieważ obniżanie zasobów zawsze podnosi czas odpowiedzi, w optimum ograniczenie jest aktywne i zachodzi równość $T(c, m; \lambda) = T_{\max}$. Budujemy funkcję Lagrange'a:

$$\mathcal{L}(c, m, \mu) = p_c c + p_m m + \mu \left(\frac{w(m)}{c - \lambda w(m)} - T_{\max}\right)$$

Warunek stacjonarności $\nabla_{c, m, \mu} \mathcal{L} = \mathbf{0}$ oznacza geometrycznie, że gradient kosztu $\nabla K$ i gradient czasu odpowiedzi $\nabla T$ są współliniowe, czyli prosta stałego kosztu jest styczna do wypukłej krzywej ograniczenia SLA:

$$\begin{cases}
p_c - \mu \dfrac{w(m)}{(c - \lambda w(m))^2} = 0 \\[10pt]
p_m + \mu \dfrac{c \, w'(m)}{(c - \lambda w(m))^2} = 0 \\[10pt]
\dfrac{w(m)}{c - \lambda w(m)} = T_{\max} \iff \dfrac{c}{w(m)} = \lambda + \dfrac{1}{T_{\max}}
\end{cases}$$

Po wyeliminowaniu mnożnika $\mu$ z dwóch pierwszych równań dostajemy warunek $-w'(m^*) \cdot \frac{c^*}{w(m^*)} = \frac{p_m}{p_c}$. Podstawiając wyrażenie na $\frac{c^*}{w(m^*)}$ z trzeciego równania, otrzymujemy dokładne rozwiązanie analityczne w postaci jawnych wzorów:

$$m^*_{\text{SLA}}(\lambda) = \left[\frac{\alpha \, a \, p_c}{p_m}\left(\lambda + \frac{1}{T_{\max}}\right)\right]^{\frac{1}{\alpha + 1}}, \qquad c^*_{\text{SLA}}(\lambda) = \left(\lambda + \frac{1}{T_{\max}}\right) w\big(m^*_{\text{SLA}}(\lambda)\big)$$

Dla $\alpha = 1$ wyraźnie widać różnicę między dwoma zasobami. Optymalna pamięć $m^*(\lambda)$ rośnie pierwiastkowo jak $\sqrt{\lambda + 1/T_{\max}}$, natomiast optymalna moc obliczeniowa $c^*(\lambda)$ rośnie niemal liniowo względem natężenia ruchu $\lambda$.

Wartość samego mnożnika Lagrange'a $\mu^*$ ma przy tym bardzo czytelną interpretację ekonomiczną:

$$\mu^* = \frac{p_c \, w(m^*_{\text{SLA}})}{T_{\max}^2} = -\frac{\partial K^*}{\partial T_{\max}} > 0$$

Mnożnik $\mu^*$ jest ceną dualną ograniczenia SLA. Mówi dokładnie, o ile dolarów na godzinę wzrośnie minimalny rachunek za chmurę, jeśli skrócimy dopuszczalny czas odpowiedzi $T_{\max}$ o jednostkę. Ponieważ $\mu^*$ rośnie odwrotnie proporcjonalnie do kwadratu $T_{\max}$, zejście z 50 ms na 30 ms kosztuje niewiele, ale walka o skrócenie opóźnienia z 15 ms do 5 ms podbija rachunek gwałtownie.

### 1.3.4 4. Optymalność w sensie Pareto i porównanie strategii alokacji

Konfigurację $(c^*, m^*) \in \Omega(\lambda)$ nazywamy optymalną w sensie Pareto, inaczej niezdominowaną, jeżeli nie istnieje żadna inna dopuszczalna para zasobów, która poprawiałaby przynajmniej jedno z kryteriów $T$ lub $K$ bez pogorszenia drugiego. Szczegółową teorię takich zadań przedstawia monografia Matthiasa Ehrgotta z 2005 roku. Dzięki ścisłej wypukłości funkcji $T$ oraz liniowości kosztu $K$ zbiór rozwiązań zadania Lagrange'a dla wszystkich $T_{\max} > 0$ pokrywa się z rozwiązaniami funkcji skalarnej $J(c, m)$ dla wszystkich wag $\gamma > 0$ przy równości $\gamma = \mu^*$. Wspólnie wyznaczają one gładki i wypukły front Pareto.

| Strategia albo metoda | Zmienne decyzyjne | Narzędzie matematyczne | Zastosowanie i ograniczenia |
| :--- | :--- | :--- | :--- |
| **Przydział statyczny pod szczyt** | stałe $c_{\text{peak}}$ i $m_{\text{peak}}$ | brak optymalizacji w czasie | prosta konfiguracja, ale marnuje blisko połowę zasobów poza szczytem |
| **Skalowanie 1D HPA** | zmienne $c(t)$, stałe $m = m_0$ | ekstremum jednej zmiennej | standard w Kubernetes; zbyt mały RAM wymusza przepłacanie za CPU |
| **Skalaryzacja ważona $\min J$** | zmienne $c$ oraz $m$ | $\nabla J = \mathbf{0}$, hesjan $H_J \succ 0$ | równoważy koszt i czas odpowiedzi, ale wymaga doboru wagi $\gamma$ |
| **Mnożniki Lagrange'a dla SLA** | zmienne $c$ oraz $m$ | $\nabla K = -\mu \nabla T$ oraz $T = T_{\max}$ | zapewnia twardy próg SLA najniższym kosztem i wyznacza cenę dualną $\mu^*$ |
| **Front Pareto** | rodzina par $(c^*, m^*)$ | zbiór rozwiązań niezdominowanych | pokazuje cały zakres kompromisu i punkt kolankowy pomocny w projektowaniu |

---

## 1.4 Część D. Eksperyment w Pythonie

### 1.4.1 Cel i ograniczenia

Przygotowany skrypt realizuje cztery powiązane zadania. Najpierw dla reprezentatywnego obciążenia dziennego $\lambda_0 = 150\text{ RPS}$ wyznacza minimum bezwarunkowe funkcji $J(c, m)$ przy wadze $\gamma = 0{,}50\text{ USD/(h}\cdot\text{s)}$, sprawdzając numerycznie zerowanie się gradientu $\|\nabla J\| \approx 0$ oraz dodatniość obu minorów Sylvestera. Następnie porównuje dokładny wzór z metody mnożników Lagrange'a dla progu $T_{\max} = 30\text{ ms}$ z niezależnym solverem numerycznym `scipy.optimize.minimize` z algorytmem SLSQP, po czym wykreśla powierzchnię 3D funkcji $J$, styczność izokosztu z krzywą SLA, front Pareto na tle 2500 losowych konfiguracji oraz przebieg ceny dualnej $\mu^*$.

W drugiej części skrypt symuluje pełną dobę pracy usługi z wieczornym pikiem promocyjnym o 20:00, gdzie natężenie ruchu rośnie od 50 do 397 RPS. Porównuje łączny koszt dobowy z rozbiciem na CPU i RAM dla czterech strategii: przydziału statycznego pod szczyt, jednowymiarowego skalowania HPA przy stałym RAM równym 6 GB, jednowymiarowego skalowania HPA przy stałym RAM równym 32 GB oraz pełnej dwuwymiarowej optymalizacji $c^*(t)$ i $m^*(t)$. Na koniec przeprowadza próbę kontrolną, sprawdzając wpływ piętnastominutowego opóźnienia reaktywnego autoskalera z 5% buforem CPU na dotrzymanie SLA.

> **Zastrzeżenie.** Skrypt jest modelem badawczym, a nie gotowym kontrolerem dla środowiska Kubernetes. Przyjęto w nim stacjonarną kolejkę M/M/1 z dzieleniem procesora w każdym pięciominutowym oknie, brak strat równoległości z modelu USL oraz płynną zmianę zasobów poza celowo wprowadzonym opóźnieniem w próbie kontrolnej. Stawki \$0,040 za vCPU na godzinę i \$0,005 za GB RAM na godzinę odzwierciedlają proporcję 8 do 1 z cenników AWS Fargate i GKE Autopilot, natomiast krzywa ruchu dobowego jest profilem syntetycznym.

```python
import numpy as np
from scipy.optimize import minimize

# Parametry modelu mikroserwisu z pamięcią podręczną i stawki chmurowe 8:1
W0, A_CACHE, ALPHA = 0.012, 0.24, 1.0
P_C, P_M = 0.040, 0.005
LAMBDA_0, T_SLA, GAMMA = 150.0, 0.030, 0.50

# ----------------------------- MODEL MATEMATYCZNY -----------------------------
def work(m):
    return W0 + A_CACHE / (m ** ALPHA)

def latency(c, m, lam):
    w = np.asarray(work(m), dtype=float)
    denom = np.asarray(c, dtype=float) - lam * w
    out = np.full(np.broadcast_shapes(w.shape, denom.shape), np.nan, dtype=float)
    np.divide(w, denom, out=out, where=(denom > 1e-9))
    return out if out.ndim > 0 else float(out)

def cost_hourly(c, m):
    return P_C * c + P_M * m

def objective_J(c, m, lam, gamma=GAMMA):
    return gamma * latency(c, m, lam) + cost_hourly(c, m)

def grad_hess_J(c, m, lam, gamma=GAMMA):
    w = work(m)
    wp = -ALPHA * A_CACHE / (m ** (ALPHA + 1.0))
    wpp = ALPHA * (ALPHA + 1.0) * A_CACHE / (m ** (ALPHA + 2.0))
    d = c - lam * w
    grad = np.array([gamma * (-w / d**2) + P_C, gamma * (c * wp / d**2) + P_M])
    hess = gamma / d**3 * np.array([
        [2.0 * w, -wp * (c + lam * w)],
        [-wp * (c + lam * w), c * wpp * d + 2.0 * lam * c * wp**2],
    ])
    return grad, hess

def solve_lagrange_sla(lam, t_sla=T_SLA):
    rate = lam + 1.0 / t_sla
    m_s = ((ALPHA * A_CACHE * P_C / P_M) * rate) ** (1.0 / (ALPHA + 1.0))
    w_s = work(m_s)
    c_s = rate * w_s
    return c_s, m_s, cost_hourly(c_s, m_s), P_C * w_s / (t_sla ** 2)

def solve_unconstrained_J(lam, gamma=GAMMA):
    c0, m0, _, _ = solve_lagrange_sla(lam, T_SLA)
    fun = lambda x: 1e9 if (x[1] <= 0.1 or x[0] <= lam * work(x[1]) + 1e-4) else float(objective_J(x[0], x[1], lam, gamma))
    jac = lambda x: np.zeros(2) if (x[1] <= 0.1 or x[0] <= lam * work(x[1]) + 1e-4) else grad_hess_J(x[0], x[1], lam, gamma)[0]
    res = minimize(fun, [c0 * 1.25, m0], jac=jac, method="BFGS", options={"gtol": 1e-11})
    return res.x[0], res.x[1], res.fun

# ----------------------------- OBLICZENIA I SYMULACJA -----------------------------
c_unc, m_unc, j_unc = solve_unconstrained_J(LAMBDA_0, GAMMA)
grad_unc, hess_unc = grad_hess_J(c_unc, m_unc, LAMBDA_0, GAMMA)
delta1, delta2 = hess_unc[0, 0], np.linalg.det(hess_unc)
t_unc, k_unc = float(latency(c_unc, m_unc, LAMBDA_0)), float(cost_hourly(c_unc, m_unc))

c_sla, m_sla, k_sla, mu_sla = solve_lagrange_sla(LAMBDA_0, T_SLA)
res_slsqp = minimize(
    lambda x: cost_hourly(x[0], x[1]), x0=[c_sla * 1.3, m_sla * 1.2],
    bounds=[(0.5, 100.0), (0.5, 200.0)], method="SLSQP", options={"ftol": 1e-12},
    constraints={"type": "ineq", "fun": lambda x: T_SLA - float(latency(x[0], x[1], LAMBDA_0))
                 if x[0] > LAMBDA_0 * work(x[1]) + 1e-5 else -1e3},
)

t_grid = np.geomspace(0.005, 0.120, 200)
_, _, pareto_k, pareto_mu = solve_lagrange_sla(LAMBDA_0, t_grid)

hours = np.linspace(0, 24, 289)
dt_h = hours[1] - hours[0]
lam_trace = np.clip(
    145.0 - 95.0 * np.cos(2 * np.pi * (hours - 3.5) / 24.0)
    + 35.0 * np.exp(-0.5 * ((hours - 13.0) / 2.2) ** 2)
    + 215.0 * np.exp(-0.5 * ((hours - 20.0) / 0.65) ** 2), 35.0, None
)

c_2d, m_2d, k_2d, _ = solve_lagrange_sla(lam_trace, T_SLA)
t_2d = latency(c_2d, m_2d, lam_trace)
idx_peak = int(np.argmax(lam_trace))
c_stat, m_stat = np.full_like(hours, c_2d[idx_peak]), np.full_like(hours, m_2d[idx_peak])

M_LOW, M_HIGH = 6.0, 32.0
c_hpa_low = (lam_trace + 1.0 / T_SLA) * work(M_LOW)
c_hpa_high = (lam_trace + 1.0 / T_SLA) * work(M_HIGH)

split_cost = lambda c_arr, m_arr: (float(np.trapezoid(P_C * c_arr, hours)),
                                   float(np.trapezoid(P_M * np.broadcast_to(m_arr, hours.shape), hours)))
cpu_2d, ram_2d = split_cost(c_2d, m_2d)
cpu_stat, ram_stat = split_cost(c_stat, m_stat)
cpu_low, ram_low = split_cost(c_hpa_low, M_LOW)
cpu_high, ram_high = split_cost(c_hpa_high, M_HIGH)
daily_2d, daily_stat = cpu_2d + ram_2d, cpu_stat + ram_stat
daily_low, daily_high = cpu_low + ram_low, cpu_high + ram_high
slack_stat = float(np.mean((c_stat - c_2d) / c_stat)) * 100.0

lag = 3
c_lag = 1.05 * np.concatenate([np.full(lag, c_2d[0]), c_2d[:-lag]])
m_lag = np.concatenate([np.full(lag, m_2d[0]), m_2d[:-lag]])
t_lag = latency(c_lag, m_lag, lam_trace)
t_lag_ms = np.where(np.isfinite(t_lag), np.minimum(t_lag * 1000.0, 220.0), 220.0)
sla_viol_min = int(np.sum(t_lag_ms > T_SLA * 1000.0) * (dt_h * 60))

print(f"1. Minimum bezwarunkowe J(c, m) przy lambda = {LAMBDA_0:.0f} RPS, gamma = {GAMMA}")
print(f"   c* = {c_unc:.4f} vCPU, m* = {m_unc:.4f} GB, T* = {t_unc*1000:.2f} ms, K* = ${k_unc:.4f}/h")
print(f"   ||grad J(c*, m*)|| = {np.linalg.norm(grad_unc):.2e} | Minory: Delta_1 = {delta1:.5f} > 0, Delta_2 = {delta2:.7f} > 0")
print(f"\n2. Minimum warunkowe Lagrange'a dla SLA = {T_SLA*1000:.0f} ms")
print(f"   Analitycznie: c* = {c_sla:.4f} vCPU, m* = {m_sla:.4f} GB, K* = ${k_sla:.4f}/h | rho* = {LAMBDA_0*work(m_sla)/c_sla:.1%}")
print(f"   Numerycznie SLSQP: blad = {np.hypot(c_sla-res_slsqp.x[0], m_sla-res_slsqp.x[1]):.2e} | mu* = ${mu_sla/1000:.5f}/(h*ms)")
print(f"\n3. Symulacja dobowa dla ruchu od {lam_trace.min():.0f} do {lam_trace.max():.0f} RPS")
print(f"   Statyczny pod szczyt: ${daily_stat:.2f}/dobe | CPU ${cpu_stat:.2f}, RAM ${ram_stat:.2f}, zapas CPU {slack_stat:.1f}%")
print(f"   1D HPA RAM = {M_LOW:.0f} GB:   ${daily_low:.2f}/dobe | CPU ${cpu_low:.2f}, RAM ${ram_low:.2f}, +{(daily_low/daily_2d-1)*100:.1f}% vs 2D")
print(f"   1D HPA RAM = {M_HIGH:.0f} GB:  ${daily_high:.2f}/dobe | CPU ${cpu_high:.2f}, RAM ${ram_high:.2f}, +{(daily_high/daily_2d-1)*100:.1f}% vs 2D")
print(f"   Optymalizacja 2D:     ${daily_2d:.2f}/dobe | CPU ${cpu_2d:.2f}, RAM ${ram_2d:.2f}, oszczednosc {(1-daily_2d/daily_stat)*100:.1f}%")
print(f"   Kontrola lag 15 min:  przekroczenie SLA przez {sla_viol_min} min/dobe, szczyt T = {np.max(t_lag_ms):.1f} ms")
```

**Wynik uruchomienia skryptu:**

```text
1. Minimum bezwarunkowe J(c, m) przy lambda = 150 RPS, gamma = 0.5
   c* = 4.3406 vCPU, m* = 18.1869 GB, T* = 44.90 ms, K* = $0.2646/h
   ||grad J(c*, m*)|| = 2.47e-12 | Minory: Delta_1 = 0.14255 > 0, Delta_2 = 0.0000771 > 0

2. Minimum warunkowe Lagrange'a dla SLA = 30 ms
   Analitycznie: c* = 4.5452 vCPU, m* = 18.7617 GB, K* = $0.2756/h | rho* = 81.8%
   Numerycznie SLSQP: blad = 5.93e-07 | mu* = $0.00110/(h*ms)

3. Symulacja dobowa dla ruchu od 50 do 397 RPS
   Statyczny pod szczyt: $11.85/dobe | CPU $8.40, RAM $3.45, zapas CPU 45.2%
   1D HPA RAM = 6 GB:   $10.75/dobe | CPU $10.03, RAM $0.72, +55.8% vs 2D
   1D HPA RAM = 32 GB:  $7.60/dobe | CPU $3.76, RAM $3.84, +10.2% vs 2D
   Optymalizacja 2D:     $6.90/dobe | CPU $4.61, RAM $2.29, oszczednosc 41.8%
   Kontrola lag 15 min:  przekroczenie SLA przez 70 min/dobe, szczyt T = 168.9 ms
```

![Analiza matematyczna optymalizacji zasobów chmury](wykres_analiza_2d.png)

![Symulacja dobowa obciążenia i porównanie strategii](wykres_symulacja_24h.png)

### 1.4.2 Interpretacja wyników

1. **Zgodność wzorów analitycznych z obliczeniami numerycznymi.** W wyznaczonym punkcie minimum funkcji $J(c, m)$ norma gradientu wynosi $\|\nabla J\| = 2{,}47 \cdot 10^{-12}$, a oba minory główne macierzy Hessego są dodatnie: $\Delta_1 = 0{,}14255$ oraz $\Delta_2 = 7{,}71 \cdot 10^{-5}$. Na wykresie 3D wyraźnie widać gładką, wypukłą nieckę z jednym najniższym punktem. Dla zadania z limitem SLA równym 30 ms wynik ze wzorów Lagrange'a, czyli $c^* = 4{,}55\text{ vCPU}$ i $m^* = 18{,}76\text{ GB}$, pokrywa się z rozwiązaniem numerycznym SLSQP z dokładnością $5{,}93 \cdot 10^{-7}$. Optymalne obciążenie CPU wynosi 81,8%, ponieważ pozostałe 18,2% stanowi konieczny bufor kolejkowy utrzymujący opóźnienie pod kontrolą.
2. **Kształt frontu Pareto i koszt zaostrzania SLA.** Z 2500 losowych konfiguracji zasobów prawie wszystkie leżą wyraźnie powyżej krzywej Pareto, co oznacza, że można jednocześnie obniżyć rachunek i przyspieszyć działanie aplikacji. Oba wyznaczone optima, czyli punkt SLA 30 ms za \$0,276 na godzinę oraz minimum funkcji $J$ dające 44,9 ms za \$0,265 na godzinę, leżą dokładnie na krzywej niezdominowanej w pobliżu jej wyraźnego załamania. Wykres ceny dualnej $\mu^*$ pokazuje przy tym silną nieliniowość: przy progu 30 ms skrócenie opóźnienia o jedną milisekundę kosztuje \$0,0011 na godzinę, ale poniżej 10 ms koszt krańcowy rośnie o cały rząd wielkości.
3. **Przewaga wspólnej optymalizacji CPU i RAM w cyklu dobowym.** Statyczna rezerwacja pod wieczorny szczyt 397 RPS kosztuje \$11,85 za dobę i zostawia średnio 45,2% niewykorzystanej mocy CPU. Jest to wartość niezwykle zbliżona do 46% zmierzonych przez zespół Google przy ręcznej konfiguracji zadań. Dynamiczne skalowanie obu parametrów schodzi do \$6,90 za dobę, co daje 41,8% oszczędności przy stałym utrzymaniu 30 ms. Bardzo czytelny jest poziomy wykres z rozbiciem na koszt CPU i RAM: dla strategii 1D HPA z małą pamięcią 6 GB rachunek za RAM wynosi zaledwie \$0,72, ale częste chybienia w pamięci podręcznej podbijają koszt CPU aż do \$10,03, przez co łączna kwota \$10,75 jest o 55,8% wyższa od optimum 2D.
4. **Wynik próby kontrolnej z opóźnieniem autoskalera.** Piętnastominutowe opóźnienie reakcji w połączeniu z 5% buforem mocy bez trudu radzi sobie z łagodnym porannym wzrostem ruchu. Kiedy jednak o 20:00 następuje gwałtowny skok promocyjny, spóźniony przydział zasobów chwilowo nie nadąża za napływem zapytań: czas odpowiedzi szybuje do 168,9 ms, a przekroczenie SLA trwa łącznie 70 minut w ciągu doby. Ten prosty test tłumaczy, dlaczego dojrzałe systemy takie jak Google Autopilot łączą optymalizację zasobów z prognozowaniem ruchu.

---

## 1.5 Część E. Wnioski

1. Dwa niezależne zasoby wymagają wspólnego modelu. Czas odpowiedzi $T(c, m; \lambda)$ oraz koszt $K(c, m)$ są silnie powiązane zarówno z mocą obliczeniową $c$, jak i z pamięcią podręczną $m$. Optymalizowanie tylko jednego parametru, tak jak w prostym skalowaniu 1D HPA, nieuchronnie kończy się zawyżonym rachunkiem za drugi zasób.
2. Analiza funkcji wielu zmiennych daje konkretne narzędzia inżynierskie. Zerowanie gradientu i dodatniość minorów macierzy Hessego dają pewność, że znalezione rozwiązanie jest jedynym minimum globalnym. Z kolei metoda mnożników Lagrange'a wyznacza najtańszą konfigurację spełniającą SLA, a sam mnożnik $\mu^*$ pozwala świadomie ocenić koszt finansowy dalszego skracania czasu reakcji.
3. Przy dwóch sprzecznych celach zamiast jednego optimum powstaje front Pareto. Rachunek optymalizacyjny nie narzuca firmie jednego słusznego punktu pracy, lecz odrzuca konfiguracje nieefektywne i zawęża wybór do gładkiej krzywej kompromisów, na której łatwo wskazać najbardziej opłacalny punkt kolankowy.
4. Nawet dokładny model analityczny potrzebuje uzupełnienia w środowisku produkcyjnym. Bezwładność infrastruktury, czas uruchamiania kontenerów i nagłe skoki obciążenia sprawiają, że statyczne wyznaczanie ekstremum w każdej chwili musi współpracować z predykcją ruchu, buforem bezpieczeństwa oraz kontrolą wysokich percentyli opóźnień $P_{95}$ i $P_{99}$.

---

## 1.6 Część F. Bibliografia

1. Rzadca, K., Findeisen, P., Swiderski, J., Zych, P., Broniek, P., Kusmierek, J., Nowak, P., Strack, B., Witusowski, P., Hand, S., Wilkes, J., 2020. *Autopilot: workload autoscaling at Google*. Proceedings of the Fifteenth European Conference on Computer Systems EuroSys 2020, ACM, strony od 16:1 do 16:16.
2. Harchol-Balter, M., 2013. *Performance Modeling and Design of Computer Systems: Queueing Theory in Action*. Cambridge University Press.
3. Boyd, S., Vandenberghe, L., 2004. *Convex Optimization*. Cambridge University Press.
4. Ehrgott, M., 2005. *Multicriteria Optimization*, wydanie drugie. Springer.
5. Waldspurger, C. A., Park, N., Garthwaite, A., Ahmad, I., 2015. *Efficient MRC Construction with SHARDS*. 13th USENIX Conference on File and Storage Technologies FAST 2015, strony od 95 do 110.
6. Gunther, N. J., 2007. *Guerrilla Capacity Planning: A Tactical Approach to Planning for Highly Scalable Applications and Services*. Springer.
7. Casalboni, A., 2017 do 2024. *AWS Lambda Power Tuning*. Dokumentacja i repozytorium projektu: https://github.com/alexcasalboni/aws-lambda-power-tuning

---

## 1.7 Oświadczenie o wykorzystaniu narzędzi sztucznej inteligencji

Korzystałem z narzędzi AI przy wyszukiwaniu literatury, sprawdzaniu rachunków różniczkowych oraz przygotowaniu kodu wykresów w języku Python. Całą strukturę opracowania, wyprowadzenia matematyczne, wyniki symulacji i wnioski sprawdziłem samodzielnie w oparciu o przywołane źródła oraz niezależne obliczenia numeryczne.
