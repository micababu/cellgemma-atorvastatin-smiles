Podałem CellGemma cztery równoważne opisy struktury atorwastatyny. Największa różnica dotyczyła tego, jak często wynik przechodził kontrolę jakości.

SMILES to tekstowy zapis struktury chemicznej. Sprawdziłem, że wszystkie cztery zapisy opisują tę samą cząsteczkę, łącznie ze stereochemią.

Nazwę leku zastąpiłem „Compound_X”. Stężenie wynosiło 1 µM. Dla każdego zapisu wykorzystałem trzy profile komórek A549 i trzy wartości ziarna losowego — dziewięć prób.

Przy rygorystycznych kryteriach przyjętych w badaniu do analizy zakwalifikowało się:

• 7/9 wyników dla kanonicznego zapisu aromatycznego.  
• 0/9 dla jednego równoważnego zapisu Kekulégo.  
• 7/9 i 8/9 dla dwóch innych zapisów aromatycznych.

Znaczenie mają też same kryteria. W dodatkowej analizie post hoc odrzuciłem nierozpoznane tokeny genów, zgodnie z krokiem parsowania opisanym przez Google. Pozostałe warunki badania zachowałem. Wynik dla zapisu Kekulégo wyniósł wtedy 1/9.

Porównanie przewidywanej ekspresji było trudniejsze. Tylko dwa z dziewięciu zaplanowanych porównań miały komplet danych. Różnice wyniosły 1,26 i 1,04 razy tyle co zaobserwowana zmienność przy losowym generowaniu odpowiedzi. Pozostałe siedem porównań pozostaje nierozstrzygniętych.

To wynik dla jednej cząsteczki, czterech konkretnych zapisów i tej konfiguracji modelu. Nie dowodzi ogólnego problemu z notacją Kekulégo ani braku rozumienia chemii.

Przy ocenie takich narzędzi pokazywałbym zarówno przewidywania, jak i liczbę prób, które w ogóle nadawały się do analizy.

Wszystkie 36 prób, powtórzenie kontrolne, kod i raport:

https://github.com/micababu/cellgemma-atorvastatin-smiles

#ComputationalBiology #AI #DrugDiscovery
