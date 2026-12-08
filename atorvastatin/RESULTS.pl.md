# Zapis SMILES a kwalifikacja wyników CellGemma

## Badanie eksploracyjne z atorwastatyną

**Michał Babula · MOSAIC**  
Niezależne eksploracyjne badanie obliczeniowe · 8 grudnia 2026 r.

[English](RESULTS.md) · [Polski](RESULTS.pl.md) · [PDF](publication/CellGemma_Study.pl.pdf)

## Streszczenie

Do CellGemma podano cztery chemicznie równoważne zapisy SMILES atorwastatyny w postaci wolnego kwasu. We wszystkich promptach użyto nazwy `Compound_X`, stężenia 1 µM, trzech dołączonych do modelu profili kontrolnych A549 oraz trzech ziaren generatora liczb losowych. Wykonano wszystkie 36 zaplanowanych wywołań i jedno dokładne powtórzenie techniczne. Przy pierwotnych, rygorystycznych kryteriach kontroli jakości do analizy zakwalifikowało się odpowiednio **7/9, 0/9, 7/9 i 8/9** wyników: dla kanonicznego zapisu aromatycznego, jednego równoważnego zapisu Kekulégo i dwóch innych aromatycznych porządków przejścia po atomach. W analizie wrażliwości przeprowadzonej po eksperymencie odrzucono tokeny genów spoza słownika dekodera, zachowując pozostałe kryteria. Liczby wyniosły wtedy **7/9, 1/9, 7/9 i 8/9**.

Tylko dwa z dziewięciu zaplanowanych porównań ekspresji miały komplet danych. Odległości między wektorami resztowymi wyniosły w nich 1,255 i 1,040 odległości wynikających ze zmiany ziarna przy zapisie kanonicznym. Siedem porównań pozostało nierozstrzygniętych. Wywołania wykluczone przez rygorystyczną kontrolę jakości pochłonęły 80,2% czasu generowania w badaniu głównym. Najwyraźniejszym wynikiem jest zależność kwalifikacji odpowiedzi od zapisu struktury w tej konkretnej konfiguracji. Badanie nie dowodzi ogólnej nieskuteczności zapisu Kekulégo ani biologicznej trafności predykcji.

## 1. Pytanie badawcze i zakres

SMILES opisuje strukturę cząsteczki za pomocą tekstu. Ten sam graf molekularny można zapisać z inną kolejnością przechodzenia po atomach lub inną notacją wiązań aromatycznych. Model przyjmujący SMILES może więc otrzymać różne teksty opisujące tę samą cząsteczkę. CellGemma przyjmuje dane o perturbacji oraz opis ekspresji komórki wyjściowej, a następnie generuje uporządkowaną listę genów ze znakami. Dekoder przekształca ją w wartości liczbowe. Badanie obejmuje cały ten proces. [1–3]

Rozdzielono dwa pytania. **Kwalifikacja wyniku** oznacza, czy odpowiedź spełnia jawnie zdefiniowane warunki dopuszczenia do analizy. **Zgodność predykcji ekspresji** oznacza, jak bardzo zmieniają się zakwalifikowane wyniki po zmianie zapisu w porównaniu ze zwykłą zmiennością losowego generowania. Niezakwalifikowana odpowiedź nie jest predykcją braku działania leku.

Badanie jednego związku przeprowadzono po pilotażu. W osobnym pilotażu panobinostat osiągnął limit 8192 nowych tokenów. Próba diagnostyczna odtworzyła ten sam początek odpowiedzi i osiągnęła 12 200 tokenów bez prawidłowego zakończenia. [Protokół badania atorwastatyny](PROTOCOL.md) określił harmonogram 36 wywołań i wyższy limit przed ich wykonaniem. Dane pilotażowe zachowano osobno; nie wchodzą do mianowników badania głównego.

## 2. Tożsamość chemiczna i schemat porównań

Użyto **obojętnej atorwastatyny w postaci wolnego kwasu**, PubChem CID 60823, a nie jej soli wapniowej. RDKit potwierdził zgodność grafu, wzoru sumarycznego, ładunku, liczby fragmentów, stereochemii i pełnego InChIKey `XUKUURHRXDUEBC-KAYWLYCHSA-N`. Każdy zapis opisywał jeden spójny graf z 41 atomami ciężkimi (bez atomów wodoru), 44 wiązaniami między nimi oraz tymi samymi dwoma określonymi centrami stereogenicznymi. Dokładne ciągi znaków i wyniki sprawdzenia znajdują się w surowym archiwum oraz [tabeli weryfikacji wejść](input_verification.csv). [4,5]

| Kod | Reprezentacja | Zaplanowane wywołania główne |
|---|---|---:|
| A | Kanoniczny aromatyczny SMILES z zapisanej wersji RDKit | 9 |
| B | Jeden równoważny zapis Kekulégo, z przejściem po atomach jak w A | 9 |
| C | Alternatywne aromatyczne przejście po atomach 1 | 9 |
| D | Alternatywne aromatyczne przejście po atomach 2 | 9 |

W każdym prompcie pozostawiono `Compound_X`, 1,0 µM i ten sam szablon. W porównaniu przy tym samym profilu i ziarnie zmieniał się wyłącznie SMILES. Stała etykieta usuwa różnicę w polu nazwy leku, ale nie uniemożliwia modelowi rozpoznania struktury.

Cztery zapisy zestawiono z trzema profilami A549 oraz ziarnami 101, 202 i 303: **4 × 3 × 3 = 36 wywołań głównych**. Profile pochodziły bezpośrednio z kontroli Tahoe dołączonych do modelu. A549 to linia komórkowa raka płuca. Nie jest modelem wątroby, a ten eksperyment nie jest badaniem otyłości. Trzy profile stanowią wyjściowe stany obliczeniowe; nie są niezależnymi biologicznymi powtórzeniami odpowiedzi na lek. Zawsze stosowano dekoder perturbacji chemicznych Tahoe. [6]

Osobna próba techniczna powtórzyła A, profil 0 i ziarno 101 z identycznym wejściem. Wywołania A z różnymi ziarnami określały zmienność generowania dla każdego profilu. Alternatywne zapisy porównywano z A przy tym samym ziarnie i profilu. Model, tokenizer i dekoder przypięto do rewizji `6212145e0131d3744171739ea5232afc6aaa7c76`.

Generowanie odbywało się w natywnym BF16 na NVIDIA L4, przy temperaturze 0,7, top-k 64, top-p 0,95 i limicie 12 200 nowych tokenów. Rekonstrukcja używała float32 na CPU. Wersje oprogramowania, identyfikatory profili, prompty i sumy kontrolne opisano w [metodach](../methods/README.md) oraz [wykonanym notatniku](Atorvastatin_v3.saved.ipynb).

## 3. Rekonstrukcja i kontrola jakości

Lista genów ze znakami w CellGemma opisuje zmiany resztowe względem punktu odniesienia zawierającego średnie przesunięcie dla zbioru danych. Niech `x` oznacza ekspresję wyjściową, a `m` średnie przesunięcie Tahoe. Wektor odniesienia to `b = max(0, x + m)`, obliczony osobno dla każdego genu. Dekoder rekonstruuje wektor resztowy `r`, a przewidywana ekspresja wynosi `y = b + r`. [2,3]

Raportujemy **zmianę całkowitą**, `y − x`, oraz **zmianę resztową**, `y − b`, dla 19 720 genów. Są to różnice w skali znormalizowanej ekspresji po transformacji log1p z logarytmem naturalnym, a nie log2 fold change. Gen pominięty w listach otrzymuje zerową zmianę resztową, choć może mieć niezerową zmianę całkowitą wynikającą z wektora odniesienia. Pozycja genu i długości list są wejściami dekodera, dlatego skrócona odpowiedź może zmieniać rekonstruowane wartości. [2,3]

**Pierwotne rygorystyczne kryteria kwalifikacji** wymagały zarejestrowanego tokenu zakończenia, poprawnych tokenów genów ze znakami znajdujących się w słowniku dekodera, braku przypisania obu kierunków temu samemu genowi i skończonych wartości liczbowych. Odpowiedzi przerwane limitem nie były rekonstruowane do analizy głównej. Wszystkie nieudane próby zachowano w archiwum i liczbie wykonanych wywołań.

Oficjalny notatnik filtruje geny względem słownika dekodera. W **analizie wrażliwości wykonanej po eksperymencie** usunięto więc tokeny genów spoza tego słownika, pozostawiając wymagania dotyczące zakończenia, poprawności składni, sprzecznych kierunków i rekonstrukcji liczbowej. Jest to odtworzenie jednego elementu oficjalnego parsera, a nie pełna oficjalna procedura kontroli jakości ani zastąpienie pierwotnej analizy. [3]

## 4. Kwalifikacja wyników zależała od zapisu

| Reprezentacja | Pierwotne rygorystyczne kryteria | Filtrowanie słownika po eksperymencie |
|---|---:|---:|
| A · Kanoniczna aromatyczna | 7/9 | 7/9 |
| B · Jeden zapis Kekulégo | 0/9 | 1/9 |
| C · Przejście aromatyczne 1 | 7/9 | 7/9 |
| D · Przejście aromatyczne 2 | 8/9 | 8/9 |
| **Łącznie** | **22/36** | **23/36** |

Wykresy zachowują angielskie etykiety, wspólne dla obu wersji raportu. Poniżej każdego zamieszczono polski opis.

![Kwalifikacja wyników przy rygorystycznej kontroli i filtrowaniu słownika](figures/publication/01_qc_yield.svg)

**Rysunek 1. Kwalifikacja zależy od podanego zapisu i przyjętych kryteriów.** Każda reprezentacja obejmuje dziewięć prób. Analiza wrażliwości odrzuca tokeny spoza słownika, zachowując pozostałe kontrole.

Dodatkowo zakwalifikowano **B, profil 1, ziarno 101**. Odpowiedź zakończyła się prawidłowo, ale zawierała tokeny `+CIMAP1B` i `+CIST1`, nieobecne w słowniku dekodera. Usunięcie tych dwóch wpisów pozwoliło dopuścić wynik. Nie uzupełniło to jednak dwóch brakujących ziaren niezbędnych do pełnego porównania ekspresji dla B.

Siedem wywołań głównych osiągnęło limit tokenów: jedno A, pięć B i jedno D. Sprzeczne kierunki zmian genów wystąpiły w dwóch odpowiedziach A, ośmiu B, dwóch C i jednej D. Kategorie błędów nakładają się. Nie wolno ich sumować jako rozłącznych grup wykluczonych prób.

![Kontrola jakości wszystkich 36 wywołań głównych](figures/publication/02_run_qc_matrix.svg)

**Rysunek 2. Zachowano wszystkie zaplanowane wywołania.** Macierz przedstawia reprezentację, profil wyjściowy i ziarno. Brakujące porównania ekspresji wynikają z niezakwalifikowanych odpowiedzi, a nie z niewykonanych prób.

Wynik B dotyczy **jednego konkretnego, równoważnego zapisu Kekulégo**, z jednym przejściem po atomach, dla jednego związku i tego promptu. Nie określa skuteczności wszystkich możliwych zapisów Kekulégo. Różnica w kwalifikacji nie rozstrzyga też, czy model korzysta z zapamiętanych ciągów znaków, wyuczonych cech struktury czy innego mechanizmu.

## 5. Zgodność ekspresji: dwa pełne porównania

Główną miarą odległości był pierwiastek średniej kwadratów różnic, RMSD, obliczony po współrzędnych wektora resztowego. Dla każdej alternatywy i profilu licznik stanowiła mediana trzech odległości od A przy zgodnych ziarnach. Mianownikiem była mediana trzech odległości między parami odpowiedzi A uzyskanych z różnych ziaren.

Obliczenie ilorazu wymagało wszystkich trzech par dopasowanych, wszystkich trzech par odniesienia, zgodnego powtórzenia technicznego i mianownika większego niż `1e-8`. Wartość powyżej 2 była określonym w protokole eksploracyjnym sygnałem do dalszej oceny technicznej, a nie progiem istotności statystycznej. Przy wspólnym profilu wyjściowym odjęcie tego samego wektora odniesienia nie zmienia RMSD. Wektor resztowy ułatwia natomiast interpretację sygnału dodanego przez model.

| Pełne porównanie | Mediana RMSD dla różnych ziaren A | Mediana RMSD dla różnych reprezentacji | Iloraz |
|---|---:|---:|---:|
| Profil 0 · C względem A | 0,011454 | 0,014375 | **1,255** |
| Profil 1 · D względem A | 0,016607 | 0,017268 | **1,040** |

![Dwa możliwe do obliczenia ilorazy i siedem niepełnych porównań](figures/publication/03_estimable_ratios.svg)

**Rysunek 3. Tylko dwa z dziewięciu porównań profil–alternatywa mają komplet wymaganych danych.** Oba ilorazy są mniejsze niż techniczny próg 2. Pozostałe siedem jest niedostępnych; nie są zerami ani dowodem zgodności predykcji.

W dwóch pełnych porównaniach odległości po zmianie reprezentacji były podobnego rzędu co obserwowana zmienność generowania dla A. Każde dotyczy jednak innej alternatywy w innym profilu. Żadne nie potwierdza spójności jednej alternatywy we wszystkich trzech profilach.

Filtrowanie słownika nadal pozostawia tylko te dwa pełne porównania. Dla B nie można obliczyć pełnego kontrastu przy żadnej z dwóch polityk kwalifikacji. Selektywne wykluczanie odpowiedzi ogranicza więc wnioski o niezmienniczości względem zapisu. W osobnej analizie rekonstrukcji usunięcie powtórzeń tego samego genu z tym samym znakiem daje ilorazy około 1,37 i 1,16, nadal poniżej progu technicznego.

Dokładne powtórzenie odtworzyło **wszystkie 1745 wygenerowanych tokenów oraz zapisane wektory ekspresji**. Potwierdza to powtarzalność jednego wywołania z tym samym wejściem i ziarnem w zapisanym środowisku. Nie usuwa zmienności między ziarnami i nie dowodzi identycznego zachowania na innym sprzęcie lub oprogramowaniu.

## 6. Czas generowania i wykluczone odpowiedzi

Generowanie w badaniu głównym trwało **200,77 minuty**. Na 22 wyniki zakwalifikowane według rygorystycznych kryteriów przypadło 39,78 minuty. Pozostałe 14 wywołań zajęło **160,98 minuty, czyli 80,2%** tego czasu. Powtórzenie techniczne dodało 2,64 minuty i nie wchodzi do mianownika badania głównego. Mierniki obejmują samo generowanie, bez pobierania danych, przygotowania środowiska i analizy.

![Czas generowania odpowiedzi zakwalifikowanych i wykluczonych](figures/publication/04_runtime_allocation.svg)

**Rysunek 4. Większość czasu generowania przypadła na odpowiedzi wykluczone przez rygorystyczną kontrolę jakości.** Jest to pomiar tej konkretnej serii i tych kryteriów, a nie ogólna ocena wydajności CellGemma. Po filtrowaniu słownika udział czasu odpowiedzi wykluczonych wynosi 79,8%.

Praktycznej dostępności wyników systemu predykcyjnego nie opisują zatem same udane odpowiedzi. Wykonanie całego harmonogramu nadal może pozostawić niepełne porównania. Zapisywanie sposobu zakończenia i kwalifikacji obok wektorów predykcji pozwala tę utratę danych zobaczyć.

## 7. Punkt odniesienia i interpretacja biologiczna

Wspólny wektor odniesienia może zwiększać pozorną zgodność zmian całkowitych. Zapisana analiza zawiera dwie różne grupy: **jedenaście par różnych SMILES z dopasowanymi ziarnami** oraz **sześć par zapisu kanonicznego z różnymi ziarnami**. Nie należy łączyć ich i opisywać jako siedemnastu niezależnych porównań reprezentacji.

| Grupa par | Liczba | Mediana Pearsona: zmiana całkowita | Mediana Pearsona: zmiana resztowa |
|---|---:|---:|---:|
| Różne SMILES, to samo ziarno | 11 | 0,6650 | 0,4064 |
| Zapis kanoniczny, różne ziarna | 6 | 0,8038 | 0,6669 |

![Korelacje zmian całkowitych i resztowych w dwóch odrębnych grupach par](figures/publication/05_baseline_correlations.svg)

**Rysunek 5. Odjęcie wspólnego punktu odniesienia zmienia interpretację zgodności.** Grupy par przedstawiono osobno. Są to opisowe analizy po eksperymencie. Pary współdzielą wywołania i nie stanowią niezależnych obserwacji biologicznych.

Pięć wcześniej określonych genów panelu cholesterolowego—**HMGCR, HMGCS1, LDLR, PCSK9 i SREBF2**—miało zerową zmianę resztową we wszystkich 22 wynikach zakwalifikowanych według rygorystycznych kryteriów. To samo dotyczy 23 wyników po filtrowaniu słownika. Całkowita zmiana HMGCR, około +0,00489, pochodziła wyłącznie z wektora odniesienia. Zerowa reszta oznacza, że dekoder nie dodał sygnału dla danego transkryptu ponad ten wektor. Nie oznacza braku biologicznego działania atorwastatyny.

Do walidacji nie użyto pomiarów komórek A549 poddanych działaniu atorwastatyny. Badanie nie pozwala określić poprawności kierunków ani wielkości zmian, zahamowania enzymu docelowego czy efektu wątrobowego, metabolicznego lub klinicznego. Zgodność obliczeniowa i trafność biologiczna wymagają odrębnej oceny.

## 8. Co wykazuje kanonizacja

Normalizacja RDKit sprawiła, że cztery reprezentacje dawały **ten sam stokenizowany prompt w obrębie każdego profilu**. Pozostały trzy odrębne prompty odpowiadające trzem profilom. Jest to sprawdzona właściwość wejścia: równoważne, zaakceptowane struktury można zapisać w tej samej postaci tekstowej, zachowując zweryfikowaną stereochemię i formę chemiczną.

Nie jest to test trafności predykcji ani gwarancja prawidłowego generowania. Sam wariant A nie przeszedł rygorystycznych kryteriów w dwóch próbach. Przy wdrażaniu konwencji wejścia należy zachować strukturę źródłową i znormalizowaną, stereochemię, formę chemiczną oraz wersję oprogramowania, a następnie ocenić cały proces względem mierzonego celu zastosowania.

## 9. Ograniczenia i wnioski

Badanie obejmuje jeden związek, jedno stężenie, cztery ustalone ciągi znaków, trzy dostarczone profile A549 i jedno środowisko generowania. Nie rozstrzygnięto obecności atorwastatyny w danych treningowych modelu. Stała nazwa eliminuje różnicę w polu nazwy, ale nie czyni związku nieznanym modelowi. Projekt główny powstał po pilotażu, a filtrowanie słownika jest jawnie analizą po eksperymencie.

Ziarna i profile są kontrolami obliczeniowymi. Współrzędne genów nie są niezależnymi powtórzeniami. Odległości parami współdzielą odpowiedzi. Wyniki nie uzasadniają zatem populacyjnego oszacowania częstości błędów, statystycznego stwierdzenia równoważności ani ogólnej teorii sposobu rozpoznawania chemii przez model.

Najważniejszą obserwacją jest **zależność kwalifikacji odpowiedzi od reprezentacji przy jawnych kryteriach**. Pierwotny wynik wyniósł 7/0/7/8, a wynik analizy z filtrowaniem słownika 7/1/7/8. Dwa kompletne porównania ekspresji miały skalę zbliżoną do zmienności generowania. Siedem pozostało nierozstrzygniętych. Raportowanie zarówno kwalifikacji, jak i warunkowej analizy ekspresji zachowuje tę różnicę.

Szersza ocena wymaga większej liczby związków i równoważnych zapisów, ustalonej polityki przetwarzania wejścia i kontroli jakości oraz dopasowanych pomiarów komórek poddanych perturbacji. Dopiero takie dane pozwalają przejść od badania spójności do oceny trafności przesiewowego badania leków.

## Dane i odtworzenie analizy

Udostępniono wszystkie próby główne, powtórzenie techniczne, dokładne prompty, identyfikatory tokenów, zakończenia, czasy i zapisane wektory. [Surowe archiwum](Atorvastatin_v3_37.zip) ma SHA-256 `a5ec6f014b7e7a2b032db863af7e73ac7dc9bf2129536f367474cee06d48ec01`.

Dostępne są [przewodnik po danych](../data/README.md), [pełne metody](../methods/README.md), [niezależna analiza publikacyjna](publication/analyze_publication.py), [zestawienie faktów liczbowych](analysis/publication_facts.json) i [generator dokumentów](publication/build_report.py). Podstawowa ponowna analiza korzysta z zapisanych wektorów i nie pobiera plików modelu. Osobna ścieżka rekonstrukcji wykorzystuje zapisany tekst i małe pliki dekodera w przypiętej wersji. Żadna z tych ścieżek nie wymaga nowych wywołań modelu na GPU. Autor: Michał Babula, MOSAIC. Jest to niezależne eksploracyjne badanie obliczeniowe.

## Piśmiennictwo

1. Google DeepMind. [CellGemma model card](https://gemma.ai/models/cellgemma/model-card/).
2. Google. [Predict cellular perturbations with CellGemma](https://gemma.ai/models/cellgemma/inference/).
3. Google. [Oficjalny notatnik inferencji, przypięta rewizja 13cc94d](https://github.com/google-gemma/docs/blob/13cc94d8f2be8935226d4e050dcba35b06b41374/docs/notebooks/cellgemma-inference.ipynb). Źródło definicji parsera, wektora odniesienia i rekonstrukcji.
4. PubChem. [Atorvastatin, CID 60823](https://pubchem.ncbi.nlm.nih.gov/compound/60823).
5. RDKit. [Funkcje SMILES i plików molekularnych](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html).
6. Google. [Model CellGemma, kontrole i dekoder Tahoe w rewizji badania](https://huggingface.co/google/cellgemma-e4b/tree/6212145e0131d3744171739ea5232afc6aaa7c76).
