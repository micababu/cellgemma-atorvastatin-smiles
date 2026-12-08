"""Polish terminology, accessible figure descriptions and display formats."""
import re


SECTIONS = {
    "Pytania badawcze": ("questions", "Pytania"),
    "Metody": ("methods", "Metody"),
    "Wyniki": ("results", "Wyniki"),
    "Co model przewidział dla atorwastatyny?": ("genes", "Panel genów"),
    "Jak wykorzystać wyniki w praktyce": ("practice", "Zastosowanie"),
    "Interpretacja i ograniczenia": ("limits", "Ograniczenia"),
    "Wnioski": ("conclusion", "Wnioski"),
    "Dane, metody i piśmiennictwo": ("evidence", "Dane i źródła"),
}
REFERENCE_NAMES = {
    "model":"Google DeepMind. Karta modelu CellGemma",
    "guide":"Google. Przewidywanie odpowiedzi komórki na perturbację za pomocą CellGemma",
    "pubchem":"PubChem. Atorwastatyna, CID 60823",
    "weights":"Google. Model CellGemma E4B, kontrole A549 i dekoder Tahoe w wersji użytej w badaniu",
    "tahoe":"Tahoe Therapeutics. Zbiór Tahoe-100M i metadane perturbacji chemicznych",
    "notebook":"Google. Oficjalny notatnik do wnioskowania za pomocą CellGemma w zweryfikowanej wersji",
    "reactome":"Reactome. Regulacja biosyntezy cholesterolu przez SREBP (SREBF), R-HSA-1655829",
    "target":"DailyMed. Informacja o leku Lipitor, punkt 12.1, mechanizm działania",
    "community":"Pham TN. Eksperymenty społecznościowe 7 i 8, kod i dane we wskazanej wersji repozytorium",
}
FIGURE_TEXT = {
    "identity_figure": ("Struktura atorwastatyny w postaci wolnego kwasu i cztery równoważne zapisy SMILES",
        "Rycina 1. Tożsamość chemiczna", "Wszystkie zapisy mają tę samą stereochemię i ten sam pełny klucz InChIKey. Poniżej można skopiować każdy z czterech ciągów znaków."),
    "design_figure": ("Porównanie różnych ziaren dla zapisu kanonicznego oraz różnych zapisów dla tego samego ziarna",
        "Rycina 2. Plan porównań", "W każdej parze zastosowano ten sam profil wyjściowy komórki. Powtórzenia zapisu kanonicznego z różnymi ziarnami wyznaczają zmienność odniesienia osobno dla każdego profilu."),
    "outcomes_figure": ("Liczba użytecznych wyników dla zapisów A, B, C i D wyniosła odpowiednio 7, 0, 7 i 8 na 9 prób",
        "Rycina 3. Wynik każdej z 36 prób", "Każdy pasek obejmuje dziewięć prób. Dla zapisu Kekulé cztery generacje zakończyły się prawidłowym tokenem, lecz lista genów nie spełniła kryteriów jakości. Pozostałe pięć osiągnęło limit tokenów."),
    "ratio_figure": ("Ilorazy odległości wyniosły 1,26 dla profilu 0 i kolejności 1 oraz 1,04 dla profilu 1 i kolejności 2",
        "Rycina 4. Wpływ zapisu na tle zmienności losowania", "Wartość 1× oznacza odległość równą typowej odległości między powtórzeniami zapisu kanonicznego. Próg 2× służy analizie technicznej. Dwie kropki oznaczają kompletne porównania. Dla siedmiu pozostałych zabrakło danych."),
    "distances_figure": ("Odległości RMSD dla par ziaren zapisu kanonicznego oraz par różnych zapisów przy tym samym ziarnie",
        "Rycina 5. Odległości dla poszczególnych par", "Każdy punkt odpowiada jednej parze spełniającej kryteria jakości. Pozioma kreska wskazuje medianę, gdy dostępne były wszystkie trzy pary. Pusta kolumna oznacza brak takiej pary. Wszystkie panele mają tę samą skalę."),
    "matrix_figure": ("Macierze odległości między użytecznymi predykcjami w każdym profilu A549. Szare pola oznaczają brak porównania",
        "Rycina 6. Zgodność między pojedynczymi predykcjami", "Pole porównuje dwie predykcje dla tego samego profilu A549. Ciemniejszy odcień turkusu oznacza większą odległość. Szary oznacza brak danych. Skala jest wspólna dla trzech paneli."),
    "run_figure": ("Wynik kontroli jakości dla każdej kombinacji zapisu, ziarna i profilu A549",
        "Rycina 7. Kontrola jakości według profilu i ziarna", "Każde pole to jedna próba. Odrzucono wszystkie dziewięć wyników dla zapisu Kekulé. W profilu 2 tylko jeden wynik zapisu kanonicznego przeszedł kontrolę jakości, więc nie dało się wyznaczyć zmienności między ziarnami."),
    "agreement_figure": ("Wszystkie 17 par leży poniżej przekątnej. Korelacja Pearsona zmian resztowych jest w każdej parze niższa od korelacji zmian całkowitych",
        "Rycina 8. Jak czytać korelację po odjęciu poziomu bazowego", "Każdy punkt przedstawia tę samą parę predykcji ocenioną na dwa sposoby. Punkt poniżej przekątnej oznacza niższą korelację po odjęciu wspólnego poziomu bazowego. Tak było we wszystkich 17 parach. Niektóre pary obejmują ten sam przebieg."),
    "markers_figure": ("Dla pięciu genów gospodarki cholesterolowej zmiany resztowe były zerowe. Niezerowe reszty wystąpiły dla ATF4 w 7 z 22 prób i dla HSPA5 w 5 z 22",
        "Rycina 9. Zmiany całkowite i resztowe w panelu dziewięciu genów", "Romb oznacza medianę zmiany całkowitej, a turkusowy odcinek rozciąga się od najmniejszej do największej reszty w 22 predykcjach. Punkt na zerze oznacza, że wszystkie reszty były zerowe. Zakres opisuje zaobserwowane wyniki."),
    "time_figure": ("Czas generowania w podziale na zakwalifikowane i odrzucone wyniki. Dziewięć prób dla zapisu Kekulé zajęło łącznie 114,5 minuty",
        "Rycina 10. Czas generowania a użyteczność wyniku", "Paski obejmują 36 prób podstawowych na jednym GPU L4. Odrzucone próby zajęły około 161 z 201 minut generowania. Dokładne powtórzenie techniczne oraz czas konfiguracji są poza tym zestawieniem."),
}
TEXT = {
    "Canonical aromatic":"Kanoniczny aromatyczny", "Kekulé, same atom order":"Kekulé, ta sama kolejność atomów",
    "Aromatic traversal 1":"Aromatyczny, kolejność 1", "Aromatic traversal 2":"Aromatyczny, kolejność 2",
    "Canonical":"Kanoniczny", "Traversal 1":"Kolejność 1", "Traversal 2":"Kolejność 2", "Unavailable":"Brak danych",
    "Quality checks and generation time for nine runs per spelling":"Kontrola jakości i czas generowania dla dziewięciu prób każdego zapisu",
    "SMILES representation":"Zapis SMILES", "Usable":"Użyteczne", "Reached end":"Token końca", "Hit ceiling":"Limit tokenów",
    "Gene in both directions":"Gen na obu listach", "Minutes":"Minuty",
    "Complete expression comparisons, in normalized log1p units":"Kompletne porównania ekspresji w jednostkach znormalizowanej ekspresji po transformacji log1p",
    "Cell and alternative":"Profil i zapis", "Median canonical seed RMSD":"Mediana RMSD między ziarnami zapisu A",
    "Median matched SMILES RMSD":"Mediana RMSD między zapisami dla tego samego ziarna", "Ratio":"Iloraz",
    "Availability of every prespecified expression comparison":"Kompletność dziewięciu zaplanowanych porównań",
    "A549 profile":"Profil A549", "Alternative":"Zapis alternatywny", "Canonical seed pairs":"Pary ziaren zapisu A",
    "Matched SMILES pairs":"Pary zapisów o tym samym ziarnie",
    "Measure":"Miara", "Total change":"Zmiana całkowita", "Residual change":"Zmiana resztowa",
    "Pearson correlation":"Korelacja Pearsona", "Spearman rank correlation":"Korelacja rang Spearmana",
    "Cosine similarity":"Podobieństwo cosinusowe", "Mean absolute difference (log1p)":"Średnia różnica bezwzględna (log1p)",
    "Predefined gene panel across eligible primary predictions":"Ustalony wcześniej panel genów w zakwalifikowanych predykcjach",
    "Gene":"Gen", "Median total change":"Mediana zmiany całkowitej", "Median residual":"Mediana reszty",
    "Residual range":"Zakres reszt", "Nonzero residual":"Niezerowa reszta",
    "Recorded environment and verification":"Środowisko obliczeniowe i weryfikacja", "Item":"Parametr", "Recorded value":"Zarejestrowana wartość",
    "GPU and memory":"GPU i pamięć", "Peak allocated GPU memory":"Szczytowa alokacja pamięci GPU",
    "Transformers revision":"Wersja kodu Transformers", "RDKit in Colab":"RDKit w Colabie",
    "Model / decoder precision":"Precyzja modelu i dekodera", "Native BF16 on GPU / float32 on CPU":"Natywne BF16 na GPU / float32 na CPU",
    "Total generation time including replay":"Łączny czas generowania z powtórzeniem technicznym",
    "Median residual magnitude across eligible runs":"Mediana wielkości reszty w zakwalifikowanych próbach",
    "Median baseline-shift magnitude across the same runs":"Mediana wielkości przesunięcia bazowego w tych samych próbach",
    "Complete raw checkpoint, including all 37 run records and stored vectors":"Pełne archiwum wyników, 37 rekordów i zapisane wektory",
    "Executed Colab notebook":"Wykonany notatnik Colab", "Amended atorvastatin protocol":"Zmiana protokołu badania atorwastatyny",
    "Molecular identity and prompt verification":"Weryfikacja tożsamości związku i wejść modelu",
    "Run-level eligibility, timing and reasons for failure":"Kwalifikacja, czas i przyczyny odrzucenia każdej próby",
    "Quality checks by representation":"Kontrola jakości według zapisu", "Primary ratios and duplicate-handling sensitivities":"Ilorazy główne i analiza wrażliwości na powtórzenia genów",
    "Pairwise distances, correlations and signed gene overlaps":"Odległości, korelacje i zgodność kierunków zmian w parach",
    "Within-profile residual distance matrices":"Macierze odległości zmian resztowych według profilu",
    "All nine predefined genes in every eligible primary call":"Dziewięć zaplanowanych genów w każdej zakwalifikowanej próbie podstawowej",
    "Run-level sensitivity to duplicate gene tokens":"Wpływ powtórzeń tokenów genów w poszczególnych próbach",
    "Source audit and pinned revisions":"Weryfikacja źródeł i wersje materiałów", "Separate panobinostat pilot report":"Odrębny raport pilotażowy dotyczący panobinostatu",
    "Short scientific article":"Krótki artykuł naukowy", "Three LinkedIn drafts and selection":"Trzy propozycje wpisu na LinkedIn i uzasadnienie wyboru",
    "Selected LinkedIn post":"Wybrany wpis na LinkedIn", "LinkedIn visual, 1080 × 1350":"Grafika na LinkedIn, 1080 × 1350",
}


def display(value):
    s=str(value)
    if s in TEXT: return TEXT[s]
    if " · " in s: return " · ".join(display(t) for t in s.split(" · "))
    if " to " in s: return " do ".join(display(t) for t in s.split(" to "))
    if re.fullmatch(r"[+−-]?\d+\.\d+×?",s): return s.replace(".",",")
    if re.fullmatch(r"\d{1,3}(,\d{3})+",s): return s.replace(","," ")
    if s.startswith("A549 profile "): return s.replace("A549 profile","Profil A549")
    if s.startswith("Median agreement across "): return f"Mediany miar zgodności dla {s.split()[3]} zakwalifikowanych par"
    if s.startswith("Signed top-"): return f"Współczynnik Jaccarda, {s.split()[1][4:]} największych zmian z uwzględnieniem kierunku"
    if s.endswith(" minutes"): return display(s.split()[0])+" min"
    if s.endswith(" RMS (log1p)"): return display(s.split()[0])+" RMS (log1p)"
    if s.endswith(" GiB visible"): return s.replace(" GiB visible"," GiB dostępnej pamięci").replace(".",",")
    if s.endswith(" GiB") or " × 10" in s: return s.replace(".",",")
    return s


SVG_TEXT = {
    "FIGURE 1     CHEMICAL IDENTITY":"RYCINA 1     TOŻSAMOŚĆ CHEMICZNA",
    "Four ways to write atorvastatin free acid":"Cztery zapisy atorwastatyny w postaci wolnego kwasu",
    "41 atoms   ·   44 bonds":"41 atomów   ·   44 wiązania", "Formal charge 0   ·   1 fragment":"Ładunek formalny 0   ·   1 fragment",
    "Canonical aromatic":"Kanoniczny aromatyczny", "Kekulé, same traversal":"Kekulé, ta sama kolejność atomów",
    "Randomized traversal 1":"Losowa kolejność atomów 1","Randomized traversal 2":"Losowa kolejność atomów 2",
    "All four share the same molecular graph, stereochemistry and full InChIKey.":"Wszystkie cztery zapisy mają ten sam graf cząsteczki, stereochemię i pełny klucz InChIKey.",
    "FIGURE 2     EXPERIMENTAL DESIGN":"RYCINA 2     PLAN BADANIA",
    "How much does the SMILES string change the prediction?":"Jak bardzo zapis SMILES zmienia predykcję?",
    "Atorvastatin free acid, 1.0 µM   ·   Four equivalent strings   ·   Three A549 input profiles":"Atorwastatyna, wolny kwas, 1,0 µM   ·   Cztery równoważne zapisy   ·   Trzy profile A549",
    "Sampling variation":"Zmienność losowania","Representation variation":"Wpływ zapisu SMILES",
    "Use canonical SMILES for both predictions.":"Zapis kanoniczny dla obu predykcji.",
    "Pair each alternative with the canonical string.":"Każdy wariant w parze z zapisem kanonicznym.",
    "101 vs 202    /    101 vs 303    /    202 vs 303":"101 i 202    /    101 i 303    /    202 i 303",
    "101 vs 101    /    202 vs 202    /    303 vs 303":"101 i 101    /    202 i 202    /    303 i 303",
    "Primary metric":"Główna miara","RMS difference across 19,720 residual gene-expression values.":"Różnica RMS dla zmian resztowych ekspresji 19 720 genów.",
    "Compare the median matched-seed distance with the median canonical distance.":"Porównanie median odległości między zapisami i między ziarnami.",
    "Compute a separate ratio for each alternative and each profile.":"Osobny iloraz dla każdego wariantu i profilu.",
    "Technical replay":"Powtórzenie", "Repeat the canonical input from profile 0 with seed 101.":"Powtórzenie zapisu kanonicznego, profil 0, ziarno 101.",
    "Check the generated tokens and reconstructed vectors for exact agreement.":"Sprawdzenie identyczności tokenów i zrekonstruowanych wektorów.",
    "36 primary predictions and one replay":"36 predykcji podstawowych i jedno powtórzenie",
    "Every call uses Compound_X, the Tahoe decoder, fixed sampling settings and native BF16 on L4.":"W każdej próbie użyto Compound_X, dekodera Tahoe, tych samych ustawień losowania i BF16 na L4.",
    "Sampling seed":"Ziarno losowania","Canonical":"Kanoniczny","Traversal 1":"Kolejność 1","Traversal 2":"Kolejność 2",
    "Pass":"OK","QC fail":"Błąd","Unrun":"Brak","Atorvastatin expression eligibility":"Które predykcje atorwastatyny spełniły kryteria jakości?",
    "seed pairs":"pary ziaren", "Traversal":"Kolejność", "Residual RMS difference (log1p)":"RMSD zmian resztowych (log1p)",
    "Canonical sampling and matched-seed SMILES comparisons":"Odległości między powtórzeniami zapisu A oraz między zapisami",
    "Pairwise distances across eligible atorvastatin predictions":"Odległości między parami zakwalifikowanych predykcji",
    "A  Canonical     B  Kekulé     C  Traversal 1     D  Traversal 2     •     Grey  unavailable":"A  Kanoniczny     B  Kekulé     C  Kolejność 1     D  Kolejność 2     •     Szary  brak porównania",
    **{f"A549 profile {p}":f"Profil A549 {p}" for p in range(3)},
}
