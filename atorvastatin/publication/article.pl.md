# Ta sama cząsteczka, inna kwalifikacja wyników: test CellGemma z atorwastatyną

**Michał Babula · MOSAIC**  
Niezależne eksploracyjne badanie obliczeniowe · 8 grudnia 2026 r.

[Pełny raport](../RESULTS.pl.md) · [English](article.md)

Niewielki eksperyment z CellGemma pokazał różnicę, którą trzeba uwzględnić przed interpretacją biologiczną: chemicznie równoważne opisy tego samego leku różniły się częstością uzyskiwania odpowiedzi kwalifikujących się do analizy.

Cztery ciągi SMILES opisywały atorwastatynę w postaci wolnego kwasu, z tym samym grafem molekularnym i stereochemią. Każdy podano pod etykietą `Compound_X`, przy stężeniu 1 µM, dla trzech dostarczonych profili A549 i trzech ziaren generatora liczb losowych. Wykonano i zapisano wszystkie 36 wywołań oraz jedno dokładne powtórzenie techniczne.

Przy pierwotnych, rygorystycznych kryteriach kontroli jakości uzyskano **7/9, 0/9, 7/9 i 8/9 zakwalifikowanych odpowiedzi**. Osobna analiza po eksperymencie, usuwająca tokeny genów spoza słownika dekodera, dała **7/9, 1/9, 7/9 i 8/9**.

Wynik dotyczy kwalifikacji odpowiedzi w tej konfiguracji. Nie dowodzi, że model nie rozumie chemii ani że cały system zapisu jest nieskuteczny.

## Po co zmieniać zapis cząsteczki?

SMILES koduje strukturę chemiczną jako tekst. Można rozpocząć zapis od innego atomu, przejść po grafie w innej kolejności albo inaczej przedstawić wiązania aromatyczne, nadal opisując ten sam związek. RDKit potwierdził zgodność pełnego InChIKey, formy chemicznej i określonej stereochemii wszystkich czterech zapisów. [1]

A był kanonicznym zapisem aromatycznym z użytej wersji oprogramowania. B stanowił jeden równoważny zapis Kekulégo: zachowywał przejście po atomach z A, ale przedstawiał wiązania jawnie. C i D były dwoma innymi aromatycznymi przejściami po atomach. W porównaniach przy zgodnym profilu i ziarnie nazwa leku, stężenie, szablon promptu i profil komórki pozostawały takie same.

Pozwala to oddzielić pytanie o reprezentację wejścia od pytania biologicznego. Atorwastatyna dostarczała konkretnej struktury. Eksperyment nie badał skuteczności leku, wiązania celu ani działania u człowieka.

## Kryteria kontroli jakości są częścią wyniku

CellGemma generuje uporządkowaną listę genów ze znakami. Osobny dekoder rekonstruuje wartości ekspresji. Rygorystyczne kryteria badania wymagały prawidłowego zakończenia, poprawnych tokenów genów w słowniku dekodera, braku sprzecznych kierunków zmian i skończonych wartości liczbowych. Każda wykluczona próba pozostawała w mianowniku. [2,3]

![Zakwalifikowane wyniki dla czterech reprezentacji przy dwóch określonych politykach kontroli](../figures/publication/01_qc_yield.svg)

**Kwalifikacja dziewięciu prób dla każdej reprezentacji.** Wykres ma angielskie etykiety. Analiza po eksperymencie filtruje geny spoza słownika, pozostawiając pozostałe kryteria badania. Nie jest pełną oficjalną procedurą kontroli jakości.

Oficjalny notatnik odrzuca geny spoza słownika dekodera. Zastosowanie tego elementu parsera przy zachowaniu pozostałych kryteriów dopuściło jeden dodatkowy wynik B, po usunięciu `+CIMAP1B` i `+CIST1`. Dosłowny wniosek „żaden nie przeszedł” zmienia się więc na „jeden przeszedł”. Obserwowana różnica pozostaje, ale liczba musi być podawana razem z zasadami jej wyznaczenia. [3]

B to jeden konkretny, równoważny ciąg znaków. Dziewięć prób z tym ciągiem nie określa zachowania wszystkich zapisów Kekulégo.

## Tylko dwa porównania ekspresji miały komplet danych

Kwalifikacja i zgodność ekspresji to odrębne wyniki badania. Aby ocenić zgodność, porównano alternatywny zapis z A przy dopasowanych ziarnach. Medianę odległości ekspresji podzielono następnie przez medianę odległości między odpowiedziami A uzyskanymi z różnych ziaren.

Obliczenie wymagało trzech dopasowanych par i wszystkich trzech par ziaren dla A w danym profilu. Tylko dwa z dziewięciu zaplanowanych porównań były kompletne. Ich ilorazy wyniosły **1,255 i 1,040**. W tych dwóch przypadkach różnice między reprezentacjami były zatem podobnego rzędu co obserwowana zmienność generowania.

Pozostałe siedem porównań jest nierozstrzygniętych. Nie są zerowymi różnicami ani dowodem niezmienniczości. Filtrowanie słownika nie uzupełniło żadnego kolejnego pełnego porównania.

Dokładne powtórzenie odtworzyło wszystkie 1745 wygenerowanych tokenów i zapisane wektory ekspresji. Potwierdza to powtarzalność jednego wywołania z tym samym wejściem i ziarnem w zapisanym środowisku, nie usuwając zmienności między ziarnami.

## Dostępność wyników ma koszt czasowy

Generowanie w 36 wywołaniach głównych trwało 200,77 minuty. Odpowiedzi wykluczone przez rygorystyczne kryteria zajęły 160,98 minuty, czyli **80,2% całości**. Powtórzenie techniczne, pobieranie plików, przygotowanie środowiska i analiza nie wchodzą do tego mianownika.

Nie jest to uniwersalna miara wydajności. Pokazuje jednak, po co zachowywać nieudane próby i ich czasy. Zbiór przekonujących, udanych odpowiedzi nie opisuje dostępności danych ani kosztu obliczeniowego całego procesu.

## Wspólny punkt odniesienia nie jest sygnałem swoistym dla leku

Lista genów CellGemma opisuje zmiany resztowe względem wektora zawierającego już średnie przesunięcie dla zbioru danych. Całkowita rekonstruowana zmiana łączy ten punkt odniesienia z resztą. Wartości są różnicami w skali znormalizowanej ekspresji po log1p, a nie log2 fold change. [2,3]

Wszystkie pięć wcześniej określonych genów panelu cholesterolowego miało zerową zmianę resztową w 22 wynikach zakwalifikowanych rygorystycznie oraz w 23 wynikach po filtrowaniu słownika. Całkowita zmiana HMGCR, około +0,00489, pochodziła wyłącznie z wektora odniesienia. To opis predykcji dekodera. Nie jest pomiarem zahamowania enzymu ani biologicznej odpowiedzi na atorwastatynę.

Użyto profili komórek raka płuca A549 i nie przeprowadzono walidacji na dopasowanych pomiarach po podaniu leku. Wyniki nie dostarczają więc dowodów trafności predykcji wątrobowych, związanych z otyłością ani klinicznych.

## Co wynika z eksperymentu?

Kanonizacja sprawiła, że cztery reprezentacje dawały ten sam znormalizowany, stokenizowany prompt **w obrębie każdego profilu komórki**. Trzy prompty dla różnych profili pozostały odrębne. Potwierdza to tożsamość wejścia, nie trafność predykcji. Sam wariant A dwukrotnie nie spełnił rygorystycznych kryteriów.

Praktyczny wniosek jest konkretny: obok porównań ekspresji należy podawać liczbę prób i zakwalifikowanych odpowiedzi, zachować zasady kontroli jakości i oddzielać zgodność obliczeniową od walidacji biologicznej.

Było to badanie eksploracyjne po pilotażu, obejmujące jeden związek, jedno stężenie i cztery ustalone ciągi znaków. Szersza ocena wymaga większej liczby związków, równoważnych zapisów i zmierzonych odpowiedzi w docelowym układzie komórkowym.

Wszystkie próby, protokoły, prompty, tokeny, wektory i kod ponownej analizy są dostępne w [publicznym repozytorium](https://github.com/micababu/cellgemma-atorvastatin-smiles). [Pełny raport](../RESULTS.pl.md) rozdziela wyniki rygorystycznej analizy, analizy wrażliwości po eksperymencie i ograniczenia interpretacji.

## Źródła

1. RDKit. [Funkcje SMILES i plików molekularnych](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html); PubChem. [Atorvastatin, CID 60823](https://pubchem.ncbi.nlm.nih.gov/compound/60823).
2. Google. [Przewodnik inferencji CellGemma](https://gemma.ai/models/cellgemma/inference/).
3. Google. [Przypięty oficjalny notatnik inferencji](https://github.com/google-gemma/docs/blob/13cc94d8f2be8935226d4e050dcba35b06b41374/docs/notebooks/cellgemma-inference.ipynb).
4. Babula M, MOSAIC. [Dane i metody badania](https://github.com/micababu/cellgemma-atorvastatin-smiles).
