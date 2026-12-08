# Czy CellGemma przewiduje tę samą odpowiedź dla różnych zapisów tej samej cząsteczki?

[English](RESULTS.md) · [Polski](RESULTS.pl.md)

Cztery sposoby zapisu atorwastatyny w postaci wolnego kwasu i trzy profile ekspresji komórek raka płuca A549.

Dla kanonicznego zapisu aromatycznego atorwastatyny **7 z 9 prób** dało profil ekspresji spełniający kryteria jakości. Po zapisaniu wiązań aromatycznych jako naprzemiennych wiązań pojedynczych i podwójnych, przy tej samej kolejności atomów, kryteria spełniło **0 z 9 prób**. Tylko w **2 z 9** zaplanowanych porównań uzyskaliśmy komplet danych do oceny różnic ekspresji. W tych dwóch przypadkach odległość między predykcjami po zmianie kolejności atomów wyniosła **1,26 i 1,04 razy** tyle co odległość między powtórzeniami zapisu kanonicznego z różnymi ziarnami losowania.

## Pytania badawcze

SMILES to sposób przedstawienia struktury chemicznej za pomocą tekstu. Chemik może rozpocząć zapis od innego atomu albo inaczej oznaczyć wiązania aromatyczne, zachowując dokładnie tę samą cząsteczkę. CellGemma otrzymuje taki tekst wraz z opisem wyjściowego stanu komórki i przewiduje zmiany ekspresji genów. Możemy więc zmienić sam zapis i sprawdzić, co stanie się z predykcją. <sup>[1](#ref-model), [2](#ref-guide)</sup>

1. **Jak często każdy zapis daje użyteczną predykcję?** Zanim zespół porówna związki w badaniu przesiewowym, potrzebuje kompletnego profilu ekspresji, który przeszedł kontrolę jakości.
2. **Czy zmiana zapisu wpływa na ekspresję silniej niż losowość samego modelu?** Punktem odniesienia są różnice między powtórzeniami tego samego wejścia. Ziarno losowania określa początek sekwencji liczb pseudolosowych używanej przy generowaniu.
3. **Czy wynik powtarza się dla różnych stanów wyjściowych komórki?** Każdy zapis przetestowaliśmy w trzech profilach A549. Sprawdziliśmy również, czy kanonikalizacja ujednolica wejście i czy model przewiduje dodatkową odpowiedź dla wybranych genów gospodarki cholesterolowej i stresu komórkowego.

## Metody

### Jeden związek i cztery zweryfikowane zapisy

Badaliśmy **atorwastatynę w postaci wolnego kwasu w stężeniu 1,0 µM**. Identyfikator tej postaci w PubChem to CID 60823. W RDKit potwierdziliśmy dla czterech zapisów identyczny graf cząsteczki, konfigurację obu stereocentrów, wzór sumaryczny oraz pełny klucz InChIKey. Każdy zapis obejmował 41 atomów, 44 wiązania i jeden fragment o zerowym ładunku formalnym. Kontrola tożsamości pozwoliła jednoznacznie odróżnić badaną postać od soli wapniowej atorwastatyny. <sup>[3](#ref-pubchem)</sup>

**A** oznacza kanoniczny aromatyczny SMILES wygenerowany przez ustaloną wersję RDKit. **B** zachowuje kolejność atomów z A, a pierścienie aromatyczne przedstawia za pomocą jawnych wiązań pojedynczych i podwójnych (zapis Kekulé). W **C** i **D** zachowano notację aromatyczną i wybrano dwie inne kolejności zapisu atomów.

<details>
<summary>Pokaż strukturę cząsteczki i cztery pełne zapisy SMILES</summary>

<figure>

![Struktura atorwastatyny w postaci wolnego kwasu i cztery równoważne zapisy SMILES](figures/pl/figure_1_identity.svg)

<figcaption>

**Rycina 1. Tożsamość chemiczna.** Wszystkie zapisy mają tę samą stereochemię i ten sam pełny klucz InChIKey. Poniżej można skopiować każdy z czterech ciągów znaków.

<span class="figure-tools">[Pobierz SVG](figures/pl/figure_1_identity.svg)</span>

</figcaption>
</figure>

**A · Kanoniczny aromatyczny**

`CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O`

**B · Kekulé, ta sama kolejność atomów**

`CC(C)C1=C(C(=O)NC2=CC=CC=C2)C(-C2=CC=CC=C2)=C(-C2C=CC(F)=CC=2)N1CC[C@@H](O)C[C@@H](O)CC(=O)O`

**C · Aromatyczny, kolejność 1**

`c1c(NC(c2c(n(CC[C@@H](O)C[C@@H](O)CC(O)=O)c(c2-c2ccccc2)-c2ccc(cc2)F)C(C)C)=O)cccc1`

**D · Aromatyczny, kolejność 2**

`c1cc(-c2c(-c3ccc(cc3)F)n(CC[C@H](C[C@H](CC(=O)O)O)O)c(c2C(Nc2ccccc2)=O)C(C)C)ccc1`

Pełny InChIKey · `XUKUURHRXDUEBC-KAYWLYCHSA-N`

</details>

### Co sprawdza każde porównanie?

| Porównanie | Co zmieniono? | Co mierzymy? |
|---|---|---|
| Dokładne powtórzenie techniczne | Identyczny zapis kanoniczny, profil A549 nr 0, ziarno 101 i te same ustawienia. | Czy w tym środowisku można dokładnie odtworzyć wynik? |
| Powtórzenia zapisu kanonicznego | Tylko ziarno losowania. Użyto wartości 101, 202 i 303. | Jak bardzo predykcje różnią się na skutek losowania kolejnych tokenów? |
| Równoważne zapisy SMILES | Tylko zapis cząsteczki. Każdą alternatywę zestawiono z A przy tym samym ziarnie i profilu. | Jak duża jest różnica między zapisami przy dopasowanych warunkach losowania? |

Wykonaliśmy **4 zapisy × 3 ziarna × 3 profile = 36 predykcji podstawowych** oraz jedno dokładne powtórzenie techniczne. We wszystkich wejściach użyto nazwy `Compound_X`, tego samego stężenia oraz ustalonego szablonu. Źródłem trzech profili wyjściowych były komórki kontrolne A549 dołączone do modelu. W każdej próbie użyto tej samej wersji CellGemma, natywnej precyzji BF16 na NVIDIA L4 i dekodera Tahoe dla perturbacji chemicznych. <sup>[4](#ref-weights), [5](#ref-tahoe)</sup>

<details>
<summary>Pokaż schemat porównań</summary>

<figure>

![Porównanie różnych ziaren dla zapisu kanonicznego oraz różnych zapisów dla tego samego ziarna](figures/pl/figure_2_design.svg)

<figcaption>

**Rycina 2. Plan porównań.** W każdej parze zastosowano ten sam profil wyjściowy komórki. Powtórzenia zapisu kanonicznego z różnymi ziarnami wyznaczają zmienność odniesienia osobno dla każdego profilu.

<span class="figure-tools">[Pobierz SVG](figures/pl/figure_2_design.svg)</span>

</figcaption>
</figure>

</details>

### Jak z tekstu powstaje profil ekspresji?

CellGemma generuje uporządkowaną listę genów, których ekspresja ma wzrosnąć lub spaść. Dekoder Tahoe wykorzystuje kierunek zmiany, pozycję genu na liście oraz spodziewaną ekspresję bazową do rekonstrukcji wartości dla **19 720 genów**. Warunkiem zakwalifikowania predykcji był udokumentowany token końca, poprawne nazwy genów i kierunki zmian oraz skończone wartości liczbowe po rekonstrukcji. Przypisanie jednego genu do obu kierunków powodowało odrzucenie wyniku. Wszystkie odrzucone próby uwzględniono w liczbie wykonanych generacji i zachowano w archiwum. <sup>[2](#ref-guide), [6](#ref-notebook)</sup>

**Zmiana całkowita** jest różnicą między przewidywaną ekspresją a ekspresją w wyjściowej komórce kontrolnej. **Zmiana resztowa**, dalej także „reszta”, wskazuje, jak bardzo przewidywana ekspresja odbiega od wspólnego poziomu bazowego. Ten poziom zawiera już średnie przesunięcie ekspresji w danych Tahoe. Reszta pozwala zatem odczytać sygnał, który model dodał ponad to średnie przesunięcie.

Główną miarą była **odległość RMSD**, czyli pierwiastek ze średniej kwadratów różnic między dwiema predykcjami resztowymi dla wszystkich 19 720 genów. Zero oznacza identyczne wektory. Dla każdej alternatywy w danym profilu podzieliliśmy medianę trzech odległości między zapisami przy tym samym ziarnie przez medianę trzech odległości między różnymi ziarnami zapisu kanonicznego. Wartość 1 oznacza równe odległości. Wartość przekraczająca 2 stanowiła ustalony wcześniej sygnał do dodatkowej analizy technicznej.

<details>
<summary>Pokaż wzory, ustawienia losowania i reguły postępowania z brakującymi wynikami</summary>

Wyjściowe profile znormalizowano do docelowej wielkości biblioteki 1543 i zastosowano logarytm naturalny z jedności powiększonej o znormalizowaną ekspresję (log1p). Szablon Google zawierał dwie listy maksymalnie 1000 genów o dodatniej ekspresji, uporządkowane malejąco według jej wartości. Jedna opisywała komórkę kontrolną, druga jej poziom bazowy. Tokeny każdego wejścia były zgodne z zamrożonym zapisem. <sup>[2](#ref-guide), [6](#ref-notebook)</sup>

Niech <i>x</i> oznacza wyjściową ekspresję, <i>m</i> średnie przesunięcie Tahoe, a <i>y</i> ekspresję przewidywaną. Poziom bazowy dla genu wynosi <i>b</i> = max(0, <i>x</i> + <i>m</i>). Zmiana całkowita wynosi <i>y</i> − <i>x</i>, a resztowa <i>y</i> − <i>b</i>. Przy obliczaniu bezwzględnej odległości między dwiema predykcjami w tym samym profilu wspólny poziom bazowy się redukuje. Jego odjęcie może natomiast zmienić korelację i kolejność genów w rankingu.

Pary ziaren dla zapisu kanonicznego to 101/202, 101/303 i 202/303. Pary dla porównań między zapisami to 101/101, 202/202 i 303/303. Iloraz obliczaliśmy wyłącznie przy dostępności wszystkich sześciu odległości, zgodnym powtórzeniu technicznym i medianie odległości kanonicznych powyżej 10⁻⁸. Jeśli po obu stronach mediana stosunku wielkości reszty do wielkości przesunięcia bazowego nie przekraczała 10%, porównanie oznaczaliśmy jako potencjalnie mało informacyjne. Analiza ma charakter opisowy. Próg techniczny nie wyznacza istotności statystycznej.

Wejścia zawierały od 4 158 do 4 168 tokenów. Generowaliśmy po jednej predykcji, z temperaturą 0,7, top-k 64 i top-p 0,95. Po zmianie protokołu dopuszczono 12 200 nowych tokenów w łącznym kontekście 16 384 tokenów. Akceptowane końcowe identyfikatory to 1 i 106. Podstawowa rekonstrukcja zachowywała sposób traktowania powtórzeń zastosowany w oficjalnym dekoderze. W analizie wrażliwości pozostawiliśmy tylko pierwsze wystąpienie każdego genu dla danego kierunku zmiany.

</details>

## Wyniki

### Jak często zapisy dawały użyteczne wyniki?

Zapisano przebieg wszystkich **36 prób podstawowych**. **22 wyniki** zakwalifikowano do analizy ekspresji, a **14 odrzucono**. Trzy zapisy aromatyczne dały łącznie 22 użyteczne profile w 27 próbach. Zapis Kekulé dał 0 użytecznych wyników w 9 próbach dla tych samych profili i ziaren. Cztery generacje Kekulé osiągnęły prawidłowy token końca, lecz nie spełniły kryteriów jakości listy genów.

<figure>

![Liczba użytecznych wyników dla zapisów A, B, C i D wyniosła odpowiednio 7, 0, 7 i 8 na 9 prób](figures/pl/generation_outcomes.svg)

<figcaption>

**Rycina 3. Wynik każdej z 36 prób.** Każdy pasek obejmuje dziewięć prób. Dla zapisu Kekulé cztery generacje zakończyły się prawidłowym tokenem, lecz lista genów nie spełniła kryteriów jakości. Pozostałe pięć osiągnęło limit tokenów.

<span class="figure-tools">[Pobierz SVG](figures/pl/generation_outcomes.svg) · [Dane wykresu (CSV)](analysis/coverage.csv)</span>

</figcaption>
</figure>

<details>
<summary>Pokaż liczby prób, przyczyny odrzucenia i czas według zapisu</summary>

<div class="table-scroll" role="region" aria-label="Kontrola jakości i czas generowania dla dziewięciu prób każdego zapisu" tabindex="0">
<table><caption>Kontrola jakości i czas generowania dla dziewięciu prób każdego zapisu</caption><thead><tr><th scope="col">Zapis SMILES</th><th scope="col">Użyteczne</th><th scope="col">Token końca</th><th scope="col">Limit tokenów</th><th scope="col">Gen na obu listach</th><th scope="col">Minuty</th></tr></thead>
<tbody>
<tr><th scope="row">A · Kanoniczny aromatyczny</th><td>7 / 9</td><td>8</td><td>1</td><td>2</td><td>40,1</td></tr>
<tr><th scope="row">B · Kekulé, ta sama kolejność atomów</th><td>0 / 9</td><td>4</td><td>5</td><td>8</td><td>114,5</td></tr>
<tr><th scope="row">C · Aromatyczny, kolejność 1</th><td>7 / 9</td><td>9</td><td>0</td><td>2</td><td>14,7</td></tr>
<tr><th scope="row">D · Aromatyczny, kolejność 2</th><td>8 / 9</td><td>8</td><td>1</td><td>1</td><td>31,5</td></tr></tbody></table>
</div>

</details>

Token końca oznacza, że ostatni wygenerowany token był jednym z dwóch dopuszczalnych terminatorów. Osiągnięcie limitu i przypisanie genu do obu kierunków mogą wystąpić w tej samej próbie. W całym badaniu 7 prób osiągnęło limit tokenów. Kolejnych 7 zakończyło się terminatorem, lecz nie przeszło kontroli jakości.

### W dwóch porównaniach można było zmierzyć wpływ kolejności atomów

Spośród **dziewięciu zaplanowanych porównań** (trzy alternatywy w każdym z trzech profili) kompletne dane uzyskano dla **dwóch**. W profilu 0 iloraz odległości dla wariantu 1 i odległości między powtórzeniami kanonicznymi wyniósł 1,26. W profilu 1 odpowiedni iloraz dla wariantu 2 wyniósł 1,04. Oba wyniki znalazły się poniżej progu dwukrotności. W obu porównaniach sygnał resztowy był dostatecznie silny, aby można było interpretować iloraz zgodnie z protokołem.

<figure>

![Ilorazy odległości wyniosły 1,26 dla profilu 0 i kolejności 1 oraz 1,04 dla profilu 1 i kolejności 2](figures/pl/sampling_ratio.svg)

<figcaption>

**Rycina 4. Wpływ zapisu na tle zmienności losowania.** Wartość 1× oznacza odległość równą typowej odległości między powtórzeniami zapisu kanonicznego. Próg 2× służy analizie technicznej. Dwie kropki oznaczają kompletne porównania. Dla siedmiu pozostałych zabrakło danych.

<span class="figure-tools">[Pobierz SVG](figures/pl/sampling_ratio.svg) · [Dane wykresu (CSV)](analysis/ratios.csv)</span>

</figcaption>
</figure>

<div class="table-scroll" role="region" aria-label="Kompletne porównania ekspresji w jednostkach znormalizowanej ekspresji po transformacji log1p" tabindex="0">
<table><caption>Kompletne porównania ekspresji w jednostkach znormalizowanej ekspresji po transformacji log1p</caption><thead><tr><th scope="col">Profil i zapis</th><th scope="col">Mediana RMSD między ziarnami zapisu A</th><th scope="col">Mediana RMSD między zapisami dla tego samego ziarna</th><th scope="col">Iloraz</th></tr></thead>
<tbody>
<tr><th scope="row">A549 0 · Kolejność 1</th><td>0,01145</td><td>0,01437</td><td>1,26×</td></tr>
<tr><th scope="row">A549 1 · Kolejność 2</th><td>0,01661</td><td>0,01727</td><td>1,04×</td></tr></tbody></table>
</div>

**Jak odczytać pierwszy wiersz?** Mediana odległości między zapisami przy tym samym ziarnie wyniosła 0,01437. Mediana odległości między powtórzeniami zapisu kanonicznego z różnymi ziarnami wyniosła 0,01145. Ich iloraz to 1,26. W tej skali odległość między zapisami była o około 26% większa od odległości odniesienia. Tę ostatnią oszacowano na podstawie trzech ziaren.

Dla zapisu Kekulé nie uzyskano żadnej zakwalifikowanej pary. W profilu 2 tylko jeden wynik zapisu kanonicznego spełnił kryteria jakości, więc zabrakło odniesienia dla zmienności losowania. W innych niekompletnych porównaniach dostępne były tylko jedna lub dwie pary dopasowane według ziarna. Ich odległości pozostają dostępne poniżej. Odrzuconemu wynikowi nie można przypisać liczbowej różnicy ekspresji.

<details>
<summary>Pokaż dziewięć zaplanowanych porównań i wszystkie próby według profilu i ziarna</summary>

<div class="table-scroll" role="region" aria-label="Kompletność dziewięciu zaplanowanych porównań" tabindex="0">
<table><caption>Kompletność dziewięciu zaplanowanych porównań</caption><thead><tr><th scope="col">Profil A549</th><th scope="col">Zapis alternatywny</th><th scope="col">Pary ziaren zapisu A</th><th scope="col">Pary zapisów o tym samym ziarnie</th><th scope="col">Iloraz</th></tr></thead>
<tbody>
<tr><th scope="row">0</th><td>Kekulé</td><td>3 / 3</td><td>0 / 3</td><td>Brak danych</td></tr>
<tr><th scope="row">0</th><td>Kolejność 1</td><td>3 / 3</td><td>3 / 3</td><td>1,26×</td></tr>
<tr><th scope="row">0</th><td>Kolejność 2</td><td>3 / 3</td><td>2 / 3</td><td>Brak danych</td></tr>
<tr><th scope="row">1</th><td>Kekulé</td><td>3 / 3</td><td>0 / 3</td><td>Brak danych</td></tr>
<tr><th scope="row">1</th><td>Kolejność 1</td><td>3 / 3</td><td>1 / 3</td><td>Brak danych</td></tr>
<tr><th scope="row">1</th><td>Kolejność 2</td><td>3 / 3</td><td>3 / 3</td><td>1,04×</td></tr>
<tr><th scope="row">2</th><td>Kekulé</td><td>0 / 3</td><td>0 / 3</td><td>Brak danych</td></tr>
<tr><th scope="row">2</th><td>Kolejność 1</td><td>0 / 3</td><td>1 / 3</td><td>Brak danych</td></tr>
<tr><th scope="row">2</th><td>Kolejność 2</td><td>0 / 3</td><td>1 / 3</td><td>Brak danych</td></tr></tbody></table>
</div>

<figure>

![Odległości RMSD dla par ziaren zapisu kanonicznego oraz par różnych zapisów przy tym samym ziarnie](figures/pl/distances.svg)

<figcaption>

**Rycina 5. Odległości dla poszczególnych par.** Każdy punkt odpowiada jednej parze spełniającej kryteria jakości. Pozioma kreska wskazuje medianę, gdy dostępne były wszystkie trzy pary. Pusta kolumna oznacza brak takiej pary. Wszystkie panele mają tę samą skalę.

<span class="figure-tools">[Pobierz SVG](figures/pl/distances.svg) · [Dane wykresu (CSV)](analysis/pairs.csv)</span>

</figcaption>
</figure>

<figure>

![Macierze odległości między użytecznymi predykcjami w każdym profilu A549. Szare pola oznaczają brak porównania](figures/pl/residual_matrix.svg)

<figcaption>

**Rycina 6. Zgodność między pojedynczymi predykcjami.** Pole porównuje dwie predykcje dla tego samego profilu A549. Ciemniejszy odcień turkusu oznacza większą odległość. Szary oznacza brak danych. Skala jest wspólna dla trzech paneli.

<span class="figure-tools">[Pobierz SVG](figures/pl/residual_matrix.svg) · [Dane wykresu (CSV)](analysis/residual_matrix.csv)</span>

</figcaption>
</figure>

<figure>

![Wynik kontroli jakości dla każdej kombinacji zapisu, ziarna i profilu A549](figures/pl/coverage.svg)

<figcaption>

**Rycina 7. Kontrola jakości według profilu i ziarna.** Każde pole to jedna próba. Odrzucono wszystkie dziewięć wyników dla zapisu Kekulé. W profilu 2 tylko jeden wynik zapisu kanonicznego przeszedł kontrolę jakości, więc nie dało się wyznaczyć zmienności między ziarnami.

<span class="figure-tools">[Pobierz SVG](figures/pl/coverage.svg) · [Dane wykresu (CSV)](analysis/coverage.csv)</span>

</figcaption>
</figure>

</details>

### Powtarzalność techniczna i rola poziomu bazowego

Po dokładnym powtórzeniu zapisu kanonicznego w profilu 0 sekwencja **wszystkich 1 745 wygenerowanych tokenów** i wszystkie zapisane wektory ekspresji były identyczne. Sekwencja tokenów była również zgodna z uzyskaną dla tego samego wejścia we wcześniejszym pilotażu na L4. Potwierdza to powtarzalność dla tej konkretnej kontroli technicznej.

W 17 zakwalifikowanych parach mediana korelacji Pearsona wyniosła **0,724 dla zmian całkowitych i 0,565 dla zmian resztowych**. Obniżyła się również zgodność kierunków wśród 50 genów z największymi zmianami. Uwzględnienie wspólnego przesunięcia bazowego zwiększało więc obserwowane podobieństwo predykcji.

<figure>

![Wszystkie 17 par leży poniżej przekątnej. Korelacja Pearsona zmian resztowych jest w każdej parze niższa od korelacji zmian całkowitych](figures/pl/baseline_agreement.svg)

<figcaption>

**Rycina 8. Jak czytać korelację po odjęciu poziomu bazowego.** Każdy punkt przedstawia tę samą parę predykcji ocenioną na dwa sposoby. Punkt poniżej przekątnej oznacza niższą korelację po odjęciu wspólnego poziomu bazowego. Tak było we wszystkich 17 parach. Niektóre pary obejmują ten sam przebieg.

<span class="figure-tools">[Pobierz SVG](figures/pl/baseline_agreement.svg) · [Dane wykresu (CSV)](analysis/pairs.csv)</span>

</figcaption>
</figure>

<details>
<summary>Pokaż korelacje, zgodność kierunków zmian i odległości</summary>

<div class="table-scroll" role="region" aria-label="Mediany miar zgodności dla 17 zakwalifikowanych par" tabindex="0">
<table><caption>Mediany miar zgodności dla 17 zakwalifikowanych par</caption><thead><tr><th scope="col">Miara</th><th scope="col">Zmiana całkowita</th><th scope="col">Zmiana resztowa</th></tr></thead>
<tbody>
<tr><th scope="row">Korelacja Pearsona</th><td>0,7243</td><td>0,5645</td></tr>
<tr><th scope="row">Korelacja rang Spearmana</th><td>0,9448</td><td>0,2087</td></tr>
<tr><th scope="row">Podobieństwo cosinusowe</th><td>0,7245</td><td>0,5646</td></tr>
<tr><th scope="row">Współczynnik Jaccarda, 25 największych zmian z uwzględnieniem kierunku</th><td>0,3158</td><td>0,2500</td></tr>
<tr><th scope="row">Współczynnik Jaccarda, 50 największych zmian z uwzględnieniem kierunku</th><td>0,3889</td><td>0,2987</td></tr>
<tr><th scope="row">Współczynnik Jaccarda, 100 największych zmian z uwzględnieniem kierunku</th><td>0,4184</td><td>0,3423</td></tr>
<tr><th scope="row">Średnia różnica bezwzględna (log1p)</th><td>0,0019</td><td>0,0019</td></tr></tbody></table>
</div>

</details>

Współczynnik Jaccarda z uwzględnieniem kierunku dzieli liczbę wspólnych par „gen i kierunek” przez liczbę wszystkich różnych takich par na obu listach. Wartość 1 oznacza identyczne listy. Tabela przedstawia mediany dla tych samych 17 par. Część par zawiera tę samą predykcję. Po usunięciu powtórzeń genów w obrębie jednego kierunku dwa dostępne ilorazy wyniosły **1,37 i 1,16**. Oba nadal znajdowały się poniżej progu technicznego.

## Co model przewidział dla atorwastatyny?

Przed analizą wybraliśmy pięć genów związanych z gospodarką cholesterolową (**HMGCR, LDLR, PCSK9, HMGCS1 i SREBF2**). Dla każdego z nich **reszta wyniosła zero we wszystkich 22 zakwalifikowanych predykcjach**. Przykład HMGCR pokazuje znaczenie tego rozróżnienia. W każdej próbie przewidywana zmiana całkowita wynosiła około **+0,00489**, a zmiana resztowa wynosiła **zero**. Cały przewidywany wzrost występował już w poziomie bazowym Tahoe.

Podstawą wyboru panelu był udział białek SREBP w regulacji biosyntezy cholesterolu. Atorwastatyna hamuje reduktazę HMG-CoA kodowaną przez HMGCR. Dekoder opisuje ekspresję RNA. Ocena hamowania enzymu wymaga pomiaru jego aktywności. <sup>[7](#ref-reactome), [8](#ref-target)</sup>

W panelu stresu komórkowego ATF4 miał niezerową resztę w **7 z 22** prób, a HSPA5 w **5 z 22**. Dla obu genów występowały reszty dodatnie i ujemne. Reszty DDIT3 i HMOX1 zawsze wynosiły zero. Są to predykcje dla profili komórek raka płuca A549. Wnioski o reakcji wątroby, aktywności enzymów lub skuteczności leku wymagałyby odpowiednich pomiarów.

<figure>

![Dla pięciu genów gospodarki cholesterolowej zmiany resztowe były zerowe. Niezerowe reszty wystąpiły dla ATF4 w 7 z 22 prób i dla HSPA5 w 5 z 22](figures/pl/marker_panel.svg)

<figcaption>

**Rycina 9. Zmiany całkowite i resztowe w panelu dziewięciu genów.** Romb oznacza medianę zmiany całkowitej, a turkusowy odcinek rozciąga się od najmniejszej do największej reszty w 22 predykcjach. Punkt na zerze oznacza, że wszystkie reszty były zerowe. Zakres opisuje zaobserwowane wyniki.

<span class="figure-tools">[Pobierz SVG](figures/pl/marker_panel.svg) · [Dane wykresu (CSV)](analysis/markers.csv)</span>

</figcaption>
</figure>

<details>
<summary>Pokaż zmiany całkowite i resztowe wszystkich dziewięciu genów</summary>

<div class="table-scroll" role="region" aria-label="Ustalony wcześniej panel genów w zakwalifikowanych predykcjach" tabindex="0">
<table><caption>Ustalony wcześniej panel genów w zakwalifikowanych predykcjach</caption><thead><tr><th scope="col">Gen</th><th scope="col">Mediana zmiany całkowitej</th><th scope="col">Mediana reszty</th><th scope="col">Zakres reszt</th><th scope="col">Niezerowa reszta</th></tr></thead>
<tbody>
<tr><th scope="row">HMGCR</th><td>+0,00489</td><td>0</td><td>0 do 0</td><td>0 / 22</td></tr>
<tr><th scope="row">HMGCS1</th><td>−0,01477</td><td>0</td><td>0 do 0</td><td>0 / 22</td></tr>
<tr><th scope="row">LDLR</th><td>−0,02105</td><td>0</td><td>0 do 0</td><td>0 / 22</td></tr>
<tr><th scope="row">PCSK9</th><td>0</td><td>0</td><td>0 do 0</td><td>0 / 22</td></tr>
<tr><th scope="row">SREBF2</th><td>−0,01122</td><td>0</td><td>0 do 0</td><td>0 / 22</td></tr>
<tr><th scope="row">ATF4</th><td>+0,01918</td><td>0</td><td>−0,02765 do +0,08748</td><td>7 / 22</td></tr>
<tr><th scope="row">DDIT3</th><td>−0,00046</td><td>0</td><td>0 do 0</td><td>0 / 22</td></tr>
<tr><th scope="row">HSPA5</th><td>−0,03846</td><td>0</td><td>−0,03250 do +0,03254</td><td>5 / 22</td></tr>
<tr><th scope="row">HMOX1</th><td>+0,00830</td><td>0</td><td>0 do 0</td><td>0 / 22</td></tr></tbody></table>
</div>

Jednostką jest znormalizowana ekspresja po transformacji log1p. Zakres obejmuje zakwalifikowane próby podstawowe. Reszta równa zero oznacza, że dla danego genu dekoder nie przewidział zmiany ponad poziom bazowy.

</details>

## Jak wykorzystać wyniki w praktyce

**Przy rejestracji związku ujednolić zapis i zachować dane o tożsamości.** Warto przechowywać oryginalny SMILES, kanoniczny izomeryczny SMILES, pełny klucz InChIKey, postać chemiczną i wersję RDKit. W tym badaniu kanonikalizacja sprowadziła 12 różnych wejść do 3, po jednym na profil A549. Udokumentowaną korzyścią jest identyczne wejście dla równoważnych struktur. Nawet dla zapisu kanonicznego odrzucono 2 z 9 prób. Do oceny poprawy spójności samych predykcji potrzebne byłoby sparowane porównanie wejść przed normalizacją i po niej.

**Przed przypisaniem wyniku związkowi sprawdzić, czy predykcja nadaje się do oceny.** Obok oceny należy zapisać powód zakończenia generacji, sprzeczne kierunki zmian i status rekonstrukcji. Dla dziewięciu prób z zapisem Kekulé właściwym wynikiem przesiewowym jest „brak użytecznej predykcji”. Przypisanie zera sugerowałoby brak aktywności związku. Odrzucone próby podstawowe zużyły **161 z 201 minut generowania (80%)** na L4. Ma to znaczenie zarówno dla pokrycia biblioteki związków, jak i dla planowania czasu GPU.

<figure>

![Czas generowania w podziale na zakwalifikowane i odrzucone wyniki. Dziewięć prób dla zapisu Kekulé zajęło łącznie 114,5 minuty](figures/pl/generation_time.svg)

<figcaption>

**Rycina 10. Czas generowania a użyteczność wyniku.** Paski obejmują 36 prób podstawowych na jednym GPU L4. Odrzucone próby zajęły około 161 z 201 minut generowania. Dokładne powtórzenie techniczne oraz czas konfiguracji są poza tym zestawieniem.

<span class="figure-tools">[Pobierz SVG](figures/pl/generation_time.svg) · [Dane wykresu (CSV)](analysis/coverage.csv)</span>

</figcaption>
</figure>

**Przy wyborze genów do badań sprawdzić zmiany resztowe i powtórzyć predykcję.** Warto porównać kierunek i wielkość reszty między ziarnami i profilami. Wzrost całkowitej ekspresji HMGCR nie dostarczył w tym badaniu dodatkowej przesłanki do nadania temu transkryptowi wyższego priorytetu. Powtarzalna reszta może wskazać kandydata do weryfikacji eksperymentalnej. Przy takiej liście należy podać również liczbę odrzuconych prób.

**Przed zastosowaniem CellGemma do rankingu związków ocenić trafność konkretnej decyzji.** Można odłożyć zbiór związków z pomiarami ekspresji po podaniu substancji oraz po podaniu samego nośnika w docelowym modelu komórkowym. Wcześniej należy ustalić dawkę, czas pomiaru, konwencję zapisu i kryteria jakości. Następnie można porównać model z prostym przesunięciem średnim pod względem kierunku, wielkości odpowiedzi i wyboru genów do dalszych badań. Ocenę trafności należy zestawić z odsetkiem związków, dla których uzyskano użyteczny wynik. Pytanie dotyczące wątroby wymaga właściwego modelu wątrobowego i odpowiadających mu pomiarów.

## Interpretacja i ograniczenia

Badanie obejmuje **jeden związek i jedno stężenie**. Trzy ziarna opisują losowość generowania. Trzy profile pozwalają sprawdzić wrażliwość na wyjściowy stan komórki. Badanie nie obejmowało niezależnych powtórzeń biologicznych po ekspozycji na lek. Każdy z 19 720 genów jest jedną współrzędną tej samej predykcji. Potraktowanie poszczególnych genów jako niezależnych powtórzeń prowadziłoby do pozornej precyzji statystycznej. Brakuje sparowanych pomiarów po podaniu leku do oceny trafności biologicznej. Udział atorwastatyny w danych treningowych modelu pozostaje nierozstrzygnięty.

Każdy z dwóch dostępnych ilorazów dotyczy innej kolejności atomów i innego profilu. Nie da się ocenić, czy efekt jednego wariantu powtarza się w wielu profilach. Odrzucenia koncentrowały się w określonych zapisach. Wyniki ekspresji dotyczą zatem 22 zakwalifikowanych prób. Nie pozwalają oszacować wielkości efektu ekspresyjnego zapisu Kekulé ani uogólnić wyniku na inne małe cząsteczki.

**Dlaczego panobinostat opisano osobno?** W pierwszym pilotażu kanoniczny zapis panobinostatu przy 0,5 µM osiągnął limit 8192 tokenów. Po zwiększeniu limitu do 12 200 odtworzono cały początkowy ciąg i nadal nie uzyskano tokenu końca. Powtórzenie było zgodne, a tekst zawierał sprzeczne kierunki dla części genów. Przed 36 próbami podstawowymi zapisano odrębną zmianę protokołu dotyczącą atorwastatyny. Wcześniejsze eksperymenty społecznościowe 7 i 8 stanowiły inspirację dla pytania badawczego. W próbach chemicznych użyto tam kwantyzacji 4-bitowej i limitu 280 tokenów. Nie zapisano, czy generacja zakończyła się prawidłowo. Materiały te nie rozstrzygają o efekcie dla pełnej predykcji w natywnej precyzji BF16. <sup>[9](#ref-community)</sup>

## Wnioski

Dla atorwastatyny w badanych profilach A549 **zapis SMILES wpływał na to, czy CellGemma generował użyteczny wynik**. W dwóch możliwych do oceny porównaniach zapisów aromatycznych różnice były tego samego rzędu co zmienność między ziarnami losowania. Siedem pozostałych porównań jest nierozstrzygniętych.

W badaniach farmaceutycznych CellGemma może na tej podstawie służyć **do proponowania genów do pomiaru w doświadczeniach weryfikacyjnych**. Sygnał, który powtarza się w zakwalifikowanych próbach i utrzymuje po odjęciu poziomu bazowego, stanowi hipotezę do sprawdzenia. Wybór leków na podstawie takich hipotez wymaga porównania z rzeczywistymi odpowiedziami w docelowym modelu komórkowym.

## Dane, metody i piśmiennictwo

Ryciny i pliki do pobrania są osadzone w raporcie HTML. Surowe archiwum zawiera dokładną treść wejść, identyfikatory tokenów wejściowych i wygenerowanych, informacje o zakończeniu, czasy generacji i zapisane wektory ekspresji. Każda zaplanowana próba ma własny rekord, również po odrzuceniu. Notatnik i tabele umożliwiają niezależne sprawdzenie obliczeń. [Publiczne dane i metody w GitHub](https://github.com/micababu/cellgemma-atorvastatin-smiles#data-and-methods)

<details>
<summary>Pobierz dane badania, notatnik i dokumentację źródłową</summary>

- [Pełne archiwum wyników, 37 rekordów i zapisane wektory](Atorvastatin_v3_37.zip) · ZIP · 9,2 MiB
- [Wykonany notatnik Colab](Atorvastatin_v3.saved.ipynb) · IPYNB · 340 KiB
- [Zmiana protokołu badania atorwastatyny](PROTOCOL.md) · MD · 2 KiB
- [Weryfikacja tożsamości związku i wejść modelu](input_verification.csv) · CSV · 2 KiB
- [Kwalifikacja, czas i przyczyny odrzucenia każdej próby](analysis/coverage.csv) · CSV · 8 KiB
- [Kontrola jakości według zapisu](analysis/qc_by_representation.csv) · CSV · 1 KiB
- [Ilorazy główne i analiza wrażliwości na powtórzenia genów](analysis/ratios.csv) · CSV · 2 KiB
- [Odległości, korelacje i zgodność kierunków zmian w parach](analysis/pairs.csv) · CSV · 24 KiB
- [Macierze odległości zmian resztowych według profilu](analysis/residual_matrix.csv) · CSV · 8 KiB
- [Dziewięć zaplanowanych genów w każdej zakwalifikowanej próbie podstawowej](analysis/markers.csv) · CSV · 19 KiB
- [Wpływ powtórzeń tokenów genów w poszczególnych próbach](analysis/duplicate_handling.csv) · CSV · 13 KiB
- [Weryfikacja źródeł i wersje materiałów](../CellGemma_results/sources/SOURCE_AUDIT.md) · MD · 9 KiB
- [Odrębny raport pilotażowy dotyczący panobinostatu](../followup/RESULTS.md) · MD · 4 KiB
- [Krótki artykuł naukowy](publication/article.html) · HTML · 6 KiB
- [Grafika na LinkedIn, 1080 × 1350](figures/linkedin_visual.png) · PNG · 103 KiB

</details>

<details>
<summary>Pokaż środowisko obliczeniowe, identyfikatory komórek i wyniki weryfikacji</summary>

<div class="table-scroll" role="region" aria-label="Środowisko obliczeniowe i weryfikacja" tabindex="0">
<table><caption>Środowisko obliczeniowe i weryfikacja</caption><thead><tr><th scope="col">Parametr</th><th scope="col">Zarejestrowana wartość</th></tr></thead>
<tbody>
<tr><th scope="row">GPU i pamięć</th><td>NVIDIA L4, 22,03 GiB dostępnej pamięci</td></tr>
<tr><th scope="row">Szczytowa alokacja pamięci GPU</th><td>15,06 GiB</td></tr>
<tr><th scope="row">CUDA / PyTorch</th><td>13.0 / 2.14.1+cu130</td></tr>
<tr><th scope="row">Transformers</th><td>5.27.0.dev0</td></tr>
<tr><th scope="row">Wersja kodu Transformers</th><td>1fe189c0a71497891ec86fcd2a3d16d6756e0cb4</td></tr>
<tr><th scope="row">RDKit w Colabie</th><td>2026.9.3</td></tr>
<tr><th scope="row">Precyzja modelu i dekodera</th><td>Natywne BF16 na GPU / float32 na CPU</td></tr>
<tr><th scope="row">Łączny czas generowania z powtórzeniem technicznym</th><td>203,40 min</td></tr>
<tr><th scope="row">Mediana wielkości reszty w zakwalifikowanych próbach</th><td>0,01368 RMS (log1p)</td></tr>
<tr><th scope="row">Mediana wielkości przesunięcia bazowego w tych samych próbach</th><td>0,00829 RMS (log1p)</td></tr>
<tr><th scope="row">Profil A549 0</th><td>95_006_105-lib_1873</td></tr>
<tr><th scope="row">Profil A549 1</th><td>96_177_108-lib_1873</td></tr>
<tr><th scope="row">Profil A549 2</th><td>96_165_083-lib_1882</td></tr></tbody></table>
</div>

**Wersja modelu, tokenizera i dekodera Tahoe** · `6212145e0131d3744171739ea5232afc6aaa7c76`

**SHA-256 wag dekodera** · `69715e94f9bb6b8f730ead78c64cd1236086784f7f8572ce6aa0fa6e0f6754a0`

**SHA-256 surowego archiwum** · `a5ec6f014b7e7a2b032db863af7e73ac7dc9bf2129536f367474cee06d48ec01`

Wszystkie 26 dostarczonych testów integralności na CPU zakończyło się pomyślnie. W analizie offline sprawdzono rekonstrukcje zakwalifikowanych wyników za pomocą ustalonej wersji oficjalnego dekodera. Największa bezwzględna różnica liczbowa wyniosła 4,8 × 10⁻⁷ w jednostkach znormalizowanej ekspresji log1p. Łączny czas generowania jest sumą czasów 37 przebiegów, łącznie z powtórzeniem technicznym. Pomiar obejmuje samą generację. Konfigurację, pobieranie plików i analizę wykonano oddzielnie.

</details>

### Piśmiennictwo

<ol class="sources">
<li id="ref-model"><a href="https://gemma.ai/models/cellgemma/model-card/">Google DeepMind. Karta modelu CellGemma</a>.</li>
<li id="ref-guide"><a href="https://gemma.ai/models/cellgemma/inference/">Google. Przewidywanie odpowiedzi komórki na perturbację za pomocą CellGemma</a>.</li>
<li id="ref-pubchem"><a href="https://pubchem.ncbi.nlm.nih.gov/compound/60823">PubChem. Atorwastatyna, CID 60823</a>.</li>
<li id="ref-weights"><a href="https://huggingface.co/google/cellgemma-e4b/tree/6212145e0131d3744171739ea5232afc6aaa7c76">Google. Model CellGemma E4B, kontrole A549 i dekoder Tahoe w wersji użytej w badaniu</a>.</li>
<li id="ref-tahoe"><a href="https://huggingface.co/datasets/tahoebio/Tahoe-100M/tree/349e2a55f5538a3e73b32a06c6bdd8e9e87011e8">Tahoe Therapeutics. Zbiór Tahoe-100M i metadane perturbacji chemicznych</a>.</li>
<li id="ref-notebook"><a href="https://github.com/google-gemma/docs/blob/13cc94d8f2be8935226d4e050dcba35b06b41374/docs/notebooks/cellgemma-inference.ipynb">Google. Oficjalny notatnik do wnioskowania za pomocą CellGemma w zweryfikowanej wersji</a>.</li>
<li id="ref-reactome"><a href="https://reactome.org/content/detail/R-HSA-1655829">Reactome. Regulacja biosyntezy cholesterolu przez SREBP (SREBF), R-HSA-1655829</a>.</li>
<li id="ref-target"><a href="https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=a60cc18b-0631-4cf0-b021-9f52224ece65">DailyMed. Informacja o leku Lipitor, punkt 12.1, mechanizm działania</a>.</li>
<li id="ref-community"><a href="https://github.com/tinhnhatpham/cellgemma-8gb-immunotherapy/tree/ac4b60606280315c5996c4a641777cf1b75c8c52">Pham TN. Eksperymenty społecznościowe 7 i 8, kod i dane we wskazanej wersji repozytorium</a>.</li>
</ol>
