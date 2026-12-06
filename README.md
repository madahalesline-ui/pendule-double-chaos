# Pendule double : chaos et conservation de l'énergie

## Objectif
Simuler un pendule double, valider l'intégration numérique par la conservation de l'énergie et mettre en évidence la sensibilité aux conditions initiales (chaos).

## Méthode
- Équations du mouvement obtenues par la mécanique de Lagrange (deux masses de 1 kg, deux tiges de 1 m, g = 9,81 m/s²)
- Intégration numérique avec `scipy.integrate.solve_ivp` (tolérances 10⁻¹⁰)
- Conditions initiales : θ₁ = θ₂ = 90°, vitesses nulles
- Deuxième pendule identique avec θ₁ décalé de 0,001 rad

## Résultats
▶️ [Voir l'animation du pendule double](pendule.gif)

**Validation :** l'énergie totale est conservée avec une dérive relative de 1,9·10⁻⁹ sur 20 s.

**Chaos :** l'écart d'angle entre les deux pendules croît de façon exponentielle, de 10⁻³ rad à environ 1 rad en 15 à 17 s, puis sature. L'exposant de Lyapunov estimé est d'environ 0,4 s⁻¹.

![Sensibilité aux conditions initiales](chaos.png)

## Limites et améliorations
- Exposant de Lyapunov estimé à l'œil : le calculer par ajustement de l'enveloppe
- Un seul jeu de conditions initiales : tracer une carte de la divergence selon θ₁ et θ₂
- Comparer avec une implémentation RK4 écrite à la main

## Utilisation
```
pip install numpy scipy matplotlib pillow
python pendule.py
```

## Auteur
MADAHA LESLINE, UM6P, ingénierie physique
