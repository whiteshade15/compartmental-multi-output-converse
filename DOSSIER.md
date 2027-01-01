# Modèles à compartiments : la réciproque du théorème 5.14 (non réglée au 31 déc. 2026)

**Source [C]** : F. Ponce Carrión, S. Sullivant, arXiv 2611.38222, section 5 (texte lu).
Graphe orienté G à n compartiments, une fuite dans chacun (coefficient diagonal libre d_v), profil λ sur les sorties, somme des λ_o = n.
M_λ = lignes e_o A^k, 0 ≤ k < λ_o. Graphe en couches : copies (v,t), arêtes v→w et boucles v→v entre t et t+1, « créneaux » (o,k), k < λ_o, terminaux.
**Question** : si n chemins disjoints relient les n sommets du temps 0 aux n créneaux (« couplage »), a-t-on det M_λ ≠ 0 pour des coefficients génériques ? (L'autre sens est leur théorème 5.14.)

**État : ni preuve complète, ni contre-exemple.**

## Calculs (modulo un nombre premier, coefficients au hasard : un déterminant non nul est certain ; un zéro serait à confirmer)
- `lcm n 1 part 4` : tous les graphes à n = 5 (4 quarts), et n ≤ 4 : aucun échec.
- `ctr` : graphes à couplage minimaux pour les arêtes, n = 8 à 12, plus d'un million : aucun échec.
- Énoncé plus fort T* (réfuté ensuite, voir plus bas) : départs ET arrivées quelconques dans le graphe en couches (`arb2`), environ 1,8 million de cas liés, n ≤ 6 : aucun échec. De même `delay`, `arb`.
- `deg` : le degré du déterminant en chaque d_v et en chaque arête égale le maximum combinatoire, 635 000 cas, n ≤ 6 : aucun écart.
Graines : deuxième argument de chaque programme. Arguments : n, graine, densité, durée en s, puis option (voir l'en-tête). La durée fixe le nombre de cas, donc les totaux varient avec la machine.

## Correction du 31 déc., 22 h 30 UTC : T* est FAUX [P]
`tstar_faux.py` (déterminant symbolique exact) : 5 sommets, boucles partout, arêtes 1>a>b>c>4 et 1>4 ; départs (1,0), (1,3), arrivées (4,4), (4,6), plus des points à la fois départ et arrivée, qui interdisent ces points aux autres chemins. Exactement deux systèmes de chemins, mêmes arêtes et mêmes boucles, signes opposés : déterminant nul. La version « tous les sommets au temps 0 + départs retardés, arrivées en segments initiaux » est fausse aussi (39 départs, rang 38 modulo p).
Les tests sur 1,8 million de petits cas ne pouvaient pas le voir : il faut 23 départs.
La conjecture d'origine n'est PAS touchée : ses départs sont tous au temps 0. `relais` (sorties d'ordre 1 servant de relais, n = 9, 12, 16, graphes minimaux) : 563 860 cas, aucun échec.

## Réduction (RELUE le 31 déc. : étape 1 et étape 3 prouvées, étape 2 fausse telle qu'écrite puis corrigée ; voir RELECTURE.md)
Notations : h(v) = max_o (λ_o − dist(v,o)), t_v = h(v) − 1 (dernier instant utile en v).
1. Si v n'est pas une sortie, le coefficient de d_v^{t_v} dans det M_λ(G) est la somme, sur les sorties o qui atteignent ce maximum, de ± c_o · det M_{λ−e_o}(G−v), où c_o = somme des produits d'arêtes des plus courts chemins v→o.
2. Il existe toujours v et o tels que (G−v, λ−e_o) ait encore un couplage. Argument : prendre un couplage avec le moins de déplacements. À un jeton u dont le sommet est revisité, associer son premier visiteur ; à un jeton v non revisité, associer le premier jeton rencontré par « attendre en v jusqu'à t_v, puis suivre un chemin critique fixé ». Cette application a un cycle ; faire tourner les fins de chemins le long du cycle donne un nouveau couplage. Un cycle fait seulement de sommets revisités diminuerait le nombre de déplacements, donc le cycle contient un v non revisité, qui attend maintenant jusqu'à t_v.
3. Conséquence : s'il n'y a qu'une sortie o possible à l'étape 1 à chaque retrait, det ≠ 0 par récurrence. C'est le cas dès qu'au plus une sortie a λ_o ≥ 2.
**Trou** : quand plusieurs sorties sont ex æquo, la somme de l'étape 1 pourrait s'annuler.

## Pistes fermées (ne pas refaire)
- « Dans un graphe minimal, il existe v avec une seule sortie possible » : FAUX, rare (n = 11 : λ = (6,4,1,0,…), arêtes 3>8 4>2 4>6 5>1 6>5 7>3 7>4 8>2 9>4 10>6 11>7 ; `mh`).
- « Un ensemble W de sommets retirés ensemble, atteignant exactement |W| sorties » : FAUX pour des graphes non minimaux (`clo`).
- « Pour des poids génériques le couplage optimal est unique » : FAUX, et pour T* les termes optimaux peuvent même s'annuler (`sign`, `signac`, y compris sans cycle). Pour le problème d'origine, un tirage de poids avec optimum unique a toujours été trouvé (`uniq4`).

## Prochaine étape
Ne plus passer par T*. Toute preuve doit utiliser que tous les départs sont au temps 0 et les créneaux initiaux. Reste le cas des ex æquo.

**Point le plus fragile** : la correction de l'étape 2 (le relecteur est aussi l'auteur de la correction ; elle n'a pas eu de seconde relecture).
**Ce qui ferait changer d'avis** : un graphe à couplage avec déterminant nul ; rien de tel trouvé.
**Intérêt** : lié à l'indice de commandabilité structurelle avec boucle sur chaque état (arXiv 2502.13368 [C], borne inférieure seulement) ; le passage à cet indice n'est pas vérifié.
