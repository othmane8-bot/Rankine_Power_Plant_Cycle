# Cycle de Rankine à l'ammoniac (OTEC) : DWSIM vs Python

Reproduction en Python de la simulation DWSIM « Rankine Power Plant Cycle Utilizing Ammonia with Surface and Deep-Water Heat Exchange » (Chatumba & Mtatiro, Marwadi University), puis comparaison des résultats.

- **Bibliothèque thermodynamique** : [CoolProp](http://www.coolprop.org) (`PropsSI`)
  - `PR::Ammonia` : équation d'état Peng-Robinson, comme dans DWSIM
  - `HEOS::Ammonia` : équation de Helmholtz de référence, plus précise (2e référence)
  - `HEOS::Water` : propriétés de l'eau (surface et profondeur)

## Fichiers

| Fichier | Rôle |
|---|---|
| `rankine_nh3.py` | Simulation, comparaison, graphiques |
| `comparaison.csv` | Tableau comparatif DWSIM / Python PR / Python HEOS |
| `diagrammes_Ts_Ph.png` | Diagrammes T-s et P-h du cycle |
| `comparaison_barres.png` | Barres comparatives (puissances, températures d'eau) |
| `requirements.txt` | Dépendances |

## Installation et exécution

```bash
pip install -r requirements.txt     # CoolProp numpy pandas matplotlib
python rankine_nh3.py
```

## Description du procédé

Fluide : NH3, 1 kg/s (1000 g/s). Cycle fermé :

1. **Stream 1** : vapeur saturée à 8.43441 atm (≈ 20 °C)
2. **Turbine 1 → 2** : détente jusqu'à 6.05127 atm, x = 0.9847, travail E1
3. **Condenseur HX-3 2 → 3** : liquide saturé, refroidi par l'eau profonde (5 °C)
4. **Pompe 3 → 4** : remontée à 8.43441 atm, travail E4
5. **Évaporateur HX-2 4 → 1A** : vapeur saturée, chauffé par l'eau de surface (25 °C) ; 1A = 1 (recyclage)

## Méthode

- Unités SI en interne ; fonction unique `to_kW(m, dh)` pour les puissances ; débits convertis en kg/s dès la lecture.
- **Un seul backend par cycle** : les références d'enthalpie et d'entropie de PR et de HEOS ne sont pas comparables.
- Détente isentropique en zone diphasique calculée à la main avec les entrées `PQ` (x_s = (s₁ − s_L)/(s_V − s_L)), sans flash PS.
- État 2 réel défini par (P₂, x = 0.9847) ; rendement turbine déduit : η_t = (h₁ − h₂)/(h₁ − h₂s).
- Les pressions P₁ et P₂ de DWSIM sont imposées aux deux backends. Les températures de saturation viennent donc de chaque backend (d'où de petits écarts sur T₁, T₂).
- **Hypothèse (absente du PDF)** : rendement de pompe η_p = 0.75 pour les deux backends. Il est cohérent avec la calibration sur E4 (0.748 avec HEOS ; 0.836 avec PR, dont le volume liquide est moins précis).
- Pompe adiabatique : h₄ = h₃ + (h₄s − h₃)/η_p, puis T₄ est calculée (sortie du modèle).
- Eaux : bilan d'énergie Q = ṁ_eau·Δh_eau avec les propriétés CoolProp de l'eau liquide à 1 atm.
- Assertions dans le code : 0 < η_turbine < 1, 0 < η_pompe_calibré < 1, 20 < W_turbine < 50 kW, 0.1 < W_pompe < 2 kW, bilan d'énergie fermé.

## Résultats (exécution réelle)

Conversion : 1 kcal/h = 1.163×10⁻³ kW → E1 = 32.21 kW, E4 = 0.517 kW.

| Variable | DWSIM | Python PR | Écart PR | Python HEOS | Écart HEOS |
|---|---|---|---|---|---|
| T1 (°C) | 20.0000 | 19.987 | −0.07 % | 19.912 | −0.44 % |
| T2 = T3 (°C) | 9.99996 | 10.032 | +0.32 % | 9.922 | −0.78 % |
| T4 (°C) | 10.077 | 10.121 | +0.44 % | 10.004 | −0.73 % |
| Travail turbine (kW) | 32.21 | 32.07 | −0.44 % | 26.97 | −16.3 % |
| Travail pompe (kW) | 0.517 | 0.576 | +11.4 % | 0.515 | −0.31 % |
| T eau surface sortie (°C) | 23.4342 | 23.313 | −0.52 % | 23.369 | −0.28 % |
| T eau profonde sortie (°C) | 7.04328 | 13.383 | +90 % | 13.132 | +86 % |

Autres résultats :

| Grandeur | Python PR | Python HEOS |
|---|---|---|
| η turbine | 0.747 | 0.648 |
| Q évaporateur (kW) | 1275.4 | 1233.2 |
| Q condenseur (kW) | 1243.9 | 1206.8 |
| W net (kW) | 31.49 | 26.45 |
| Rendement thermique | 2.47 % | 2.15 % |
| Fermeture du bilan Q_evap − Q_cond − W_net | ~10⁻¹³ kW | ~10⁻¹³ kW |

Rendement de Carnot (25 °C / 5 °C) : 6.71 %.
Variante prédictive PR (P = Psat(20 °C) et Psat(10 °C), rendements conservés) : P₁ = 8.438 atm, P₂ = 6.045 atm, x₂ = 0.9846, W_net = 31.6 kW, η_th = 2.48 %.

## Analyse des écarts

1. **Côté ammoniac, Python PR reproduit DWSIM** : températures à moins de 0.05 K, puissance de turbine à 0.4 %. C'est attendu : même équation d'état, mêmes pressions.
2. **HEOS s'écarte de 16 % sur la turbine.** Ce n'est pas un bug : PR surestime l'écart d'enthalpie vapeur entre 20 °C et 10 °C par rapport à l'équation de référence. PR est donc moins précis que HEOS pour l'ammoniac, mais c'est le modèle de DWSIM.
3. **Pompe** : le travail de pompe est faible (~0.5 kW), donc sensible au volume liquide de PR (qui donne une densité moins exacte que HEOS) et à l'hypothèse η_p. L'écart de 11 % sur PR représente seulement 0.06 kW.
4. **Eau de surface** : écart de 0.1 K sur la sortie. Mais la charge déduite des eaux DWSIM (≈ 1185 kW avec cp ≈ 4.19 kJ/kg/K) est inférieure de 7 % à h₁ − h₄ de l'ammoniac PR (1275 kW). DWSIM n'est donc pas parfaitement cohérent entre ses deux côtés non plus.
5. **Eau profonde : écart majeur, d'origine DWSIM.** Dans DWSIM, l'eau profonde (5 °C, 1 atm) a une fraction vapeur de 0.17 à 0.19, ce qui est physiquement impossible pour de l'eau liquide. La chaleur absorbée sensiblement (35.4 kg/s × cp × 2.04 K ≈ 303 kW) ne représente qu'environ un quart de la charge de condensation (≈ 1244 kW). Le reste est probablement absorbé par une vaporisation parasite dans le calcul DWSIM (probablement un problème de définition du courant d'eau dans le package PR). Avec des propriétés d'eau correctes, il faudrait **≈ 145 kg/s** d'eau profonde pour un échauffement de 2.04 K (contre 35.4 kg/s dans DWSIM). À débit DWSIM, la sortie serait à ≈ 13.4 °C. **Ne pas considérer 7.04 °C comme un résultat physique fiable.**
6. Le rendement thermique (≈ 2.5 %) reste sous le Carnot de 6.71 %, comme attendu pour un cycle OTEC.

## Conclusion

- Côté ammoniac (turbine, condenseur, pompe, évaporateur, températures, pressions) : **bon accord DWSIM ↔ Python PR** (écarts < 0.5 % sauf la pompe), et écart de 16 % avec HEOS dû à l'équation d'état.
- Côté eau profonde : **désaccord important, attribué à une incohérence de la simulation DWSIM** (fraction vapeur non nulle pour de l'eau liquide) et non au code Python.
- Limites : η_pompe supposé (0.75) ; état 2 imposé par la valeur de x2 de DWSIM ; propriétés de l'eau supposées liquides à 1 atm.

## Référence

Borgnakke & Sonntag (1998), *Fundamentals of Thermodynamics*, 7th ed., Wiley.
