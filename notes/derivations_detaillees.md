# Projet 4 — Coude de conduite : les calculs en détail

Ce document reprend [derivations.pdf](derivations.pdf) pas à pas. Il détaille d'où vient chaque coefficient du schéma, pourquoi le gradient ne demande aucune résolution supplémentaire, et comment le cas 1D se calcule entièrement à la main. Les slides correspondantes sont dans [slides_derivations.pdf](slides_derivations.pdf).

---

## 0. Notations

| symbole | signification |
|---|---|
| $\Omega$ | domaine (carré unité), de bord $\partial\Omega$ |
| $u,\ p$ | vitesse et pression |
| $\rho\in[0,1]$ | densité de fluide : $\rho=1$ fluide, $\rho=0$ solide |
| $\mu$ | viscosité |
| $\alpha_q(\rho)$ | perméabilité inverse (terme de Brinkman) |
| $\gamma$ | fraction de volume de fluide autorisée |
| $h,\ N$ | pas de la grille, nombre de mailles |
| $K,\ L$ | mailles ; $f$ : face |
| $U,\ P$ | vitesses inconnues (faces intérieures), pressions (mailles) |
| $\Phi_h(\rho)$ | critère : énergie de l'écoulement discret |

On note $V^\top$ la transposée, $\mathbf 1=(1,\dots,1)^\top$, et « SDP » pour symétrique définie positive.

---

## 1. Le modèle continu

### 1.1 Les équations

Le fluide entre par une ouverture et sort par une autre. On impose la vitesse sur tout le bord : $u=g$, avec un profil parabolique sur les ouvertures et $g=0$ ailleurs. Les équations de Stokes–Brinkman sont

$$
-\mu\Delta u+\alpha_q(\rho)\,u+\nabla p=0,\qquad \operatorname{div}u=0\ \text{ dans }\Omega,\qquad u=g\ \text{ sur }\partial\Omega .
$$

Le terme $\alpha_q(\rho)\,u$ est une force de frottement de type Darcy. Il est nul dans le fluide ($\alpha_q(1)=0$) et très grand dans le solide ($\alpha_q(0)=\bar\alpha=2{,}5\times10^4$). Dans le solide, il freine l'écoulement presque jusqu'à l'arrêt.

**Compatibilité.** En intégrant $\operatorname{div}u=0$ sur $\Omega$ (formule de la divergence), on obtient $\int_{\partial\Omega}g\cdot n=0$ : ce qui entre doit sortir. Sans cette condition, le problème n'a pas de solution.

### 1.2 La fonction $\alpha_q$

$$
\alpha_q(\rho)=\bar\alpha\,\frac{q\,(1-\rho)}{q+\rho},\qquad q>0 .
$$

- **Valeurs aux bornes.** $\alpha_q(0)=\bar\alpha\,q/q=\bar\alpha$ et $\alpha_q(1)=0$.
- **Dérivée.** On dérive le quotient :

$$
\alpha_q'(\rho)=\bar\alpha\,q\,\frac{-(q+\rho)-(1-\rho)}{(q+\rho)^2}
=-\bar\alpha\,\frac{q\,(1+q)}{(q+\rho)^2}<0 .
$$

  $\alpha_q$ est donc strictement décroissante.
- **Dérivée seconde.** $\alpha_q''(\rho)=2\bar\alpha\,\dfrac{q(1+q)}{(q+\rho)^3}>0$ : $\alpha_q$ est convexe.
- **Limite $q\to\infty$.** $\dfrac{q}{q+\rho}\to1$, donc $\alpha_q(\rho)\to\bar\alpha(1-\rho)$ : on retrouve une interpolation affine.
- **Petit $q$.** La pente en $0$ vaut $\alpha_q'(0)=-\bar\alpha(1+q)/q$, très raide. Par exemple, pour $q=0{,}01$, on a $\alpha_q(0{,}5)\approx0{,}01\,\bar\alpha$ : une maille à moitié remplie se comporte presque comme du fluide.

### 1.3 Principe du minimum et puissance dissipée

Parmi les champs $v$ à divergence nulle et égaux à $g$ au bord, la solution $u$ minimise l'énergie

$$
E(\rho,v)=\frac12\int_\Omega\big(\mu|\nabla v|^2+\alpha_q(\rho)|v|^2\big)\,dx .
$$

La pression est le multiplicateur de Lagrange de la contrainte $\operatorname{div}v=0$. Ce principe se démontre sur le problème discret au §2.5.

**Pourquoi « la moitié de la puissance dissipée ».** La puissance dissipée par l'écoulement est la somme de la dissipation visqueuse et du frottement de Darcy :

$$
\mathcal P=\int_\Omega\big(\mu|\nabla u|^2+\alpha_q(\rho)|u|^2\big)\,dx=2\,E(\rho,u).
$$

On multiplie l'équation par $u$, on intègre et on intègre par parties. Comme $\operatorname{div}u=0$, cela donne $\mathcal P=\int_{\partial\Omega}(\mu\,\partial_nu-p\,n)\cdot g\,d\sigma$, c'est-à-dire la puissance fournie par les efforts sur les ouvertures : c'est la puissance que doit fournir la pompe.

On pose $\Phi(\rho)=E(\rho,u(\rho))=\min_vE(\rho,v)$. Le problème de conception $\min_\rho\Phi(\rho)$ minimise donc **deux fois** : d'abord en $v$ (c'est la physique), puis en $\rho$ (c'est la conception).

---

## 2. Le problème discret (2D)

### 2.1 Grille MAC et inconnues

On découpe le carré en $N=n\times n$ mailles carrées de côté $h=1/n$.

```
              u2
         +----↑----+
         |         |
     u1  →  P, ρ   →  u1          P_K, ρ_K : constants par maille (au centre)
         |         |              u1 : milieu des faces verticales
         +----↑----+              u2 : milieu des faces horizontales
              u2
```

- Sur une face du bord, la vitesse normale est connue ($u\cdot n=g\cdot n$) : ce n'est pas une inconnue.
- Les inconnues sont donc les vitesses des **faces intérieures**, regroupées dans le vecteur $U$, et les pressions $P_K$.

**Comptage.** Il y a $n(n+1)$ faces verticales, dont $n(n-1)$ intérieures, et autant de faces horizontales. On a donc $\dim U=2n(n-1)$ et $\dim P=n^2$. Pour $n=60$, cela fait $7080$ vitesses et $3600$ pressions.

### 2.2 D'où viennent les coefficients : les volumes de contrôle

On intègre chaque équation sur le volume de contrôle de son inconnue :

- l'équation de quantité de mouvement en $u_1$, sur le carré $V_f$ de côté $h$ centré sur la face $f$ (à moitié dans $K$, à moitié dans $L$) ;
- l'équation $\operatorname{div}u=0$, sur la maille $K$.

```
      +---------+---------+
      |    K  ..|..  L    |        V_f (pointillés) : carré de côté h centré sur f,
      |       : → :       |        moitié dans K, moitié dans L
      |       ..|..       |
      +---------+---------+
                f
```

**(a) Terme visqueux → $\mu L_h$.** Par la formule de la divergence, $\int_{V_f}-\mu\Delta u_1=-\mu\oint_{\partial V_f}\partial_nu_1$. On approche la dérivée normale sur chaque côté de $V_f$ (de longueur $h$) par une différence avec la face voisine, située à distance $h$ :

$$
-\mu\oint_{\partial V_f}\partial_nu_1\approx-\mu\sum_{g\sim f}\frac{U_g-U_f}{h}\,h=\mu\Big(4U_f-\sum_{g\sim f}U_g\Big)=\mu\,(L_hU)_f .
$$

C'est le laplacien à 5 points, **sans** facteur $1/h^2$, car l'équation a été intégrée sur une surface $h^2$.

- Si un voisin $g$ est une face du bord (vitesse normale connue), le terme $-\mu\,U_g$ passe au second membre $f$.
- Si le voisin tombe hors du domaine (vitesse tangentielle près d'une paroi), la paroi est à distance $h/2$ et non $h$. Le flux devient $\mu\,(U_f-g_t)/(h/2)\cdot h=2\mu(U_f-g_t)$, et le coefficient diagonal passe de $4$ à $5$. C'est exactement le « $3$ » du cas 1D (§4.3).

**(b) Terme de Brinkman → $D$.** $\alpha_q(\rho)$ vaut $\alpha_q(\rho_K)$ sur la moitié gauche de $V_f$ et $\alpha_q(\rho_L)$ sur la moitié droite, et chaque moitié a pour aire $h^2/2$ :

$$
\int_{V_f}\alpha_q(\rho)\,u_1\approx U_f\Big(\frac{h^2}{2}\alpha_q(\rho_K)+\frac{h^2}{2}\alpha_q(\rho_L)\Big)=D_{ff}\,U_f,
\qquad
D_{ff}=h^2\,\frac{\alpha_q(\rho_K)+\alpha_q(\rho_L)}{2}.
$$

D'où la moyenne arithmétique de $\alpha_q$ aux faces. $D$ est **diagonale** : le terme de Brinkman ne couple pas les faces entre elles.

**(c) Divergence → $B$.** $\int_K\operatorname{div}u=\oint_{\partial K}u\cdot n\approx h\,(U_e-U_w+U_n-U_s)$ (faces est, ouest, nord, sud) : c'est le flux sortant de $K$. On note $(BU)_K$ la partie qui porte sur les faces intérieures. Les faces du bord de $K$ (vitesses connues) passent au second membre :

$$
(BU)_K=(g_h)_K:=-h\sum_{f\subset\partial K\cap\partial\Omega}g_f\cdot n_f .
$$

**(d) Pression → $B^\top$.** Pour la face $f$ entre $K$ (à gauche) et $L$ (à droite), $f$ est la face est de $K$ (coefficient $+h$ dans la ligne $K$ de $B$) et la face ouest de $L$ (coefficient $-h$). Donc

$$
(B^\top P)_f=h\,(P_K-P_L),
$$

qui est, au signe près, $\int_{V_f}\partial_xp\approx h\,(p_L-p_K)$. La matrice $B^\top$ est donc **moins le gradient discret**, intégré sur $V_f$.

> **Convention de signe.** Avec $B=+$divergence, le système $AU+B^\top P=f$ correspond à $-\mu\Delta u+\alpha_qu-\nabla P=0$, donc $P=-p$. Si l'on prend $B=-$divergence, alors $P=p$ et $g_h$ change de signe. Rien dans la suite n'en dépend.

### 2.3 Le système de point selle, et $A$ SDP

$$
\begin{pmatrix}A(\rho)&B^\top\\ B&0\end{pmatrix}\begin{pmatrix}U\\P\end{pmatrix}=\begin{pmatrix}f\\g_h\end{pmatrix},
\qquad A(\rho)=\mu L_h+D\big(\alpha_q(\rho)\big).
$$

**$A$ est symétrique.** Le stencil de $L_h$ est symétrique (le coefficient entre $f$ et $g$ vaut $-1$ dans les deux sens) et $D$ est diagonale.

**$A$ est définie positive.** La forme quadratique de $L_h$ est une somme de carrés :

$$
U^\top L_hU=\sum_{\{f,g\}\ \text{voisines}}(U_f-U_g)^2+\sum_{f\ \text{près du bord}}c_f\,U_f^2,\qquad c_f\ge1 .
$$

Elle s'annule seulement si $U$ est constant et nul près du bord, c'est-à-dire si $U=0$. Comme $D\ge0$ (car $\alpha_q\ge0$) et $\mu>0$, $A=\mu L_h+D$ est SDP, quelle que soit $\rho$.

### 2.4 Inversibilité et les deux pièges

**Lemme.** Si $A$ est SDP et si $B$ est surjective (de rang égal à son nombre de lignes), la matrice du système est inversible.

*Preuve.* Supposons $AU+B^\top P=0$ et $BU=0$. En multipliant la première équation par $U^\top$ : $U^\top AU=-U^\top B^\top P=-(BU)^\top P=0$, donc $U=0$. Il reste $B^\top P=0$, donc $P=0$, car $B^\top$ est injective lorsque $B$ est surjective. $\square$

**Mais ici $B$ n'est pas surjective.** On a $(B^\top P)_f=h(P_K-P_L)$ pour toute face intérieure. Donc $B^\top P=0$ si et seulement si $P_K=P_L$ pour toutes les mailles voisines, c'est-à-dire si $P$ est constant (la grille est connexe) :

$$
\ker B^\top=\operatorname{Vect}(\mathbf 1),\qquad
\operatorname{Im}B=(\ker B^\top)^\perp=\Big\lbrace r\in\mathbb R^N:\ \sum_Kr_K=0\Big\rbrace .
$$

On en tire les deux pièges.

**Piège 1 : la pression n'est définie qu'à une constante près.** Si $(U,P)$ est solution, $(U,P+c\mathbf 1)$ l'est aussi, et la matrice est singulière. Deux remèdes :

- **Fixer $P_{K_0}=0$.** On supprime la ligne $K_0$ de $B$ (et la colonne correspondante de $B^\top$). La matrice $\tilde B$ obtenue est surjective et le système réduit est inversible. L'équation supprimée est automatiquement satisfaite : comme $\mathbf 1^\top B=(B^\top\mathbf 1)^\top=0$, on a $(BU)_{K_0}=-\sum_{K\ne K_0}(BU)_K=-\sum_{K\ne K_0}g_{h,K}=g_{h,K_0}$, à condition que $\sum_Kg_{h,K}=0$ (piège 2).
- **Imposer $\sum_KP_K=0$** par un multiplicateur $\lambda$ :

$$
\begin{pmatrix}A&B^\top&0\\ B&0&\mathbf 1\\ 0&\mathbf 1^\top&0\end{pmatrix}
\begin{pmatrix}U\\P\\\lambda\end{pmatrix}=\begin{pmatrix}f\\g_h\\0\end{pmatrix}.
$$

  En sommant la deuxième ligne de blocs, on trouve $N\lambda=\sum_Kg_{h,K}$. Le multiplicateur $\lambda$ **mesure donc le défaut de compatibilité** : il doit valoir $0$, et c'est un test gratuit.

**Piège 2 : la compatibilité discrète.** $BU=g_h$ a une solution si et seulement si $g_h\in\operatorname{Im}B$, c'est-à-dire $\sum_Kg_{h,K}=0$. D'après le §2.2(c),

$$
\sum_Kg_{h,K}=-h\sum_{f\subset\partial\Omega}g_f\cdot n_f ,
$$

c'est-à-dire moins le flux discret à travers le bord. Il faut donc que **le flux entrant égale le flux sortant, calculé avec les valeurs de $g$ échantillonnées aux faces**, et pas seulement $\int_{\partial\Omega}g\cdot n=0$ en continu. Pour le coude, les deux ouvertures ont la même largeur $0{,}2$, soit $12$ faces quand $h=1/60$, et sont placées de façon symétrique : leurs flux discrets coïncident. Dans un cas général, il suffit de renormaliser le profil de sortie pour que les deux sommes soient égales.

### 2.5 Principe du minimum discret

**Proposition.** $U$ minimise $J_\rho(V)=\tfrac12V^\top A(\rho)V-f^\top V$ sous la contrainte $BV=g_h$, et $P$ est le multiplicateur de cette contrainte.

*Preuve.* Soit $V$ admissible. On écrit $V=U+W$ avec $BW=BV-BU=0$. Un développement exact (car $J_\rho$ est quadratique) donne

$$
J_\rho(U+W)=J_\rho(U)+(AU-f)^\top W+\tfrac12W^\top AW .
$$

D'après la première équation du système, $AU-f=-B^\top P$, donc $(AU-f)^\top W=-P^\top BW=0$. Il reste

$$
J_\rho(U+W)=J_\rho(U)+\tfrac12W^\top AW\ \ge\ J_\rho(U),
$$

avec égalité si et seulement si $W=0$, car $A$ est SDP. Le minimiseur est donc unique et c'est $U$. $\square$

*Le multiplicateur.* Avec le lagrangien $\mathcal L(V,\Lambda)=J_\rho(V)+\Lambda^\top(BV-g_h)$, les conditions d'optimalité sont

$$
\nabla_V\mathcal L=AV-f+B^\top\Lambda=0,\qquad\nabla_\Lambda\mathcal L=BV-g_h=0 .
$$

C'est exactement le système de point selle, avec $\Lambda=P$. Le problème est convexe et la contrainte affine, donc ces conditions sont nécessaires et suffisantes.

### 2.6 Le problème de conception

$$
\min_{\rho\in\mathcal A_h}\ \Phi_h(\rho)=\tfrac12\,U^\top A(\rho)\,U-f^\top U,
\qquad
\mathcal A_h=\Big\lbrace\rho\in[0,1]^N:\ \sum_K\rho_K\le\gamma N\Big\rbrace,
$$

où $U=U(\rho)$ est la solution du système. D'après le §2.5, $\Phi_h(\rho)=\min_{BV=g_h}J_\rho(V)$ : c'est la version discrète de $\Phi(\rho)=\min_vE(\rho,v)$.

**Pourquoi le terme $-f^\top U$.** On écrit l'énergie discrète du champ complet $(U,U_\partial)$, où $U_\partial$ regroupe les vitesses connues au bord. Le couplage, par $L_h$, entre les inconnues et les valeurs du bord donne le terme croisé $-f^\top U$. Il reste une constante qui ne dépend que de $g$ :

$$
E_h(U,U_\partial)=\tfrac12U^\top AU-f^\top U+c(g).
$$

$\Phi_h$ est donc l'énergie discrète, à une constante près, et $2\Phi_h$ est la puissance dissipée, à une constante près.

**Une identité utile.** En multipliant la première équation par $U^\top$ et en utilisant $BU=g_h$ :

$$
U^\top AU=f^\top U-U^\top B^\top P=f^\top U-g_h^\top P
\quad\Longrightarrow\quad
\Phi_h=-\tfrac12\big(f^\top U+g_h^\top P\big).
$$

En 1D, cela donnera directement « puissance = débit × perte de charge » (§4.6).

**Monotonie.** Si $\rho\le\rho'$ composante par composante, alors $\alpha_q(\rho'_K)\le\alpha_q(\rho_K)$, donc $D(\rho')\le D(\rho)$ et $J_{\rho'}(V)\le J_\rho(V)$ pour tout $V$. En prenant le minimum sur $BV=g_h$, on obtient $\Phi_h(\rho')\le\Phi_h(\rho)$ : **plus de fluide, moins de dissipation**. Ce résultat ne demande aucune dérivée. Le §3.5 le retrouve avec le gradient.

---

## 3. Le gradient

### 3.1 La recette du lagrangien

On a un état $x$, un paramètre $\rho$, une équation d'état $e(x,\rho)=0$, un critère $I(x,\rho)$ et $j(\rho)=I(x(\rho),\rho)$. On pose

$$
\mathcal L(\rho,x,\Lambda)=I(x,\rho)-\Lambda\cdot e(x,\rho).
$$

Comme $e(x(\rho),\rho)=0$, on a $j(\rho)=\mathcal L(\rho,x(\rho),\Lambda)$ **pour tout** $\Lambda$. On dérive :

$$
\frac{\partial j}{\partial\rho_K}=\partial_{\rho_K}\mathcal L+\nabla_x\mathcal L\cdot\frac{\partial x}{\partial\rho_K}.
$$

La sensibilité $\partial x/\partial\rho_K$ est coûteuse à calculer. On choisit $\Lambda$ pour annuler son coefficient : $\nabla_x\mathcal L=0$, c'est-à-dire $(\partial_xe)^\top\Lambda=\nabla_xI$ (l'équation adjointe). Il reste

$$
\nabla j=\nabla_\rho I-(\partial_\rho e)^\top\Lambda .
$$

### 3.2 Application : l'adjoint vaut $(0,-P)$

On a ici :

- l'état $x=(U,P)$ ;
- l'équation $e(x,\rho)=M(\rho)\,x-b$, avec $M(\rho)=\begin{pmatrix}A(\rho)&B^\top\\B&0\end{pmatrix}$ et $b=\begin{pmatrix}f\\g_h\end{pmatrix}$ ;
- le critère $I(x,\rho)=\tfrac12U^\top A(\rho)U-f^\top U$, qui ne dépend pas de $P$.

**Étape 1 : le second membre de l'adjoint.**

$$
\nabla_xI=\begin{pmatrix}\nabla_UI\\\nabla_PI\end{pmatrix}=\begin{pmatrix}AU-f\\0\end{pmatrix}.
$$

**Étape 2 : l'équation adjointe.** $\partial_xe=M$, et $M$ est symétrique, donc $M\Lambda=\nabla_xI$. Avec $\Lambda=(\Lambda_U,\Lambda_P)$ :

$$
\begin{cases}
A\Lambda_U+B^\top\Lambda_P=AU-f\\
B\Lambda_U=0 .
\end{cases}
$$

**Étape 3 : on reconnaît la solution.** L'équation d'état donne $AU-f=-B^\top P$. Le système adjoint s'écrit donc

$$
\begin{cases}
A\Lambda_U+B^\top\Lambda_P=-B^\top P\\
B\Lambda_U=0,
\end{cases}
$$

et $(\Lambda_U,\Lambda_P)=(0,-P)$ le vérifie : $A\cdot0+B^\top(-P)=-B^\top P$ et $B\cdot0=0$. Comme $M$ est inversible (une fois la constante de pression fixée), c'est **la** solution :

$$
\boxed{\ \Lambda=(0,\,-P)\ }
$$

L'adjoint est connu dès que l'état est calculé : il n'y a **aucun système supplémentaire** à résoudre.

**Étape 4 : le gradient.** $B$, $f$ et $g_h$ ne dépendent pas de $\rho$, donc

$$
\partial_{\rho_K}e(x,\rho)=\frac{\partial M}{\partial\rho_K}x=\begin{pmatrix}\dfrac{\partial A}{\partial\rho_K}U\\[4pt]0\end{pmatrix},
\qquad
\Lambda\cdot\partial_{\rho_K}e=\Lambda_U^\top\frac{\partial A}{\partial\rho_K}U=0 .
$$

Il ne reste que la dérivée partielle du critère :

$$
\frac{\partial\Phi_h}{\partial\rho_K}=\frac12\,U^\top\frac{\partial A}{\partial\rho_K}\,U .
$$

Remarque : $\Lambda_P$ n'intervient pas du tout, car la seconde composante de $\partial_\rho e$ est nulle. L'indétermination de la pression à une constante près est donc sans effet sur le gradient.

### 3.3 Vérification directe : le théorème de l'enveloppe

On peut aussi différentier directement $\Phi_h(\rho)=\tfrac12U^\top AU-f^\top U$, avec $U=U(\rho)$ :

$$
d\Phi_h=\tfrac12U^\top(dA)\,U+U^\top A\,dU-f^\top dU=\tfrac12U^\top(dA)\,U+(AU-f)^\top dU .
$$

Or $AU-f=-B^\top P$. Et en différentiant la contrainte $BU=g_h$, où $g_h$ ne dépend pas de $\rho$, on obtient $B\,dU=0$. Donc

$$
(AU-f)^\top dU=-P^\top B\,dU=0
\qquad\Longrightarrow\qquad
d\Phi_h=\tfrac12U^\top(dA)\,U .
$$

**Lecture.** $U$ minimise déjà $J_\rho$ sur l'espace affine $\lbrace BV=g_h\rbrace$. Au premier ordre, déplacer $U$ dans cet espace ne change pas $J_\rho$ : seule compte la dépendance explicite en $\rho$. C'est le théorème de l'enveloppe : la dérivée d'un minimum est la dérivée partielle au point de minimum.

**Ce que coûteraient les sensibilités.** Pour chaque $K$, il faudrait résoudre $M\,\dfrac{\partial x}{\partial\rho_K}=-\begin{pmatrix}\frac{\partial A}{\partial\rho_K}U\\0\end{pmatrix}$, soit $N$ systèmes. On calculerait $N$ vecteurs $\partial U/\partial\rho_K$ pour les multiplier ensuite par $AU-f=-B^\top P$, ce qui donne exactement $0$ puisque $B\,\partial U/\partial\rho_K=0$. Ce travail serait entièrement inutile.

**Contre-exemple.** Pour un critère qui n'est pas l'énergie, par exemple $\tfrac12\int_\omega|u-u_d|^2$ dans une fenêtre $\omega$, le gradient $\nabla_UI$ n'est plus de la forme $-B^\top(\cdot)$. Il faut alors résoudre un vrai système adjoint (un seul, de matrice $M$).

### 3.4 Calcul explicite de $\partial A/\partial\rho_K$

- $L_h$ ne dépend pas de $\rho$, donc $\dfrac{\partial A}{\partial\rho_K}=\dfrac{\partial D}{\partial\rho_K}$.
- $D$ est diagonale, avec $D_{ff}=\tfrac{h^2}{2}\big(\alpha_q(\rho_{K(f)})+\alpha_q(\rho_{L(f)})\big)$. Elle ne dépend de $\rho_K$ que si $K$ est l'une des deux mailles voisines de $f$ :

$$
\frac{\partial D_{ff}}{\partial\rho_K}=
\begin{cases}\dfrac{h^2}{2}\,\alpha_q'(\rho_K)&\text{si }f\text{ est une face (intérieure) de }K,\\[4pt]0&\text{sinon.}\end{cases}
$$

- Donc $\dfrac{\partial A}{\partial\rho_K}=\dfrac{h^2}{2}\alpha_q'(\rho_K)\displaystyle\sum_{f\subset\partial K}e_fe_f^\top$, où $e_f$ est le vecteur de base associé à la face $f$, et

$$
\boxed{\ \frac{\partial\Phi_h}{\partial\rho_K}=\frac12\,U^\top\frac{\partial A}{\partial\rho_K}\,U
=\frac12\cdot\frac{h^2}{2}\,\alpha_q'(\rho_K)\sum_{f\subset\partial K}U_f^2
=\frac14\,\alpha_q'(\rho_K)\,h^2\sum_{f\text{ face de }K}U_f^2\ }
$$

avec $\alpha_q'(\rho)=-\bar\alpha\,\dfrac{q(1+q)}{(q+\rho)^2}$.

Trois remarques :

1. **Le $\tfrac14$** est le produit du $\tfrac12$ du critère et du $\tfrac12$ de la moyenne aux faces : chaque face « appartient » pour moitié à chacune de ses deux mailles.
2. **Les faces du bord** de $K$ (si $K$ touche $\partial\Omega$) ne portent pas d'inconnue et n'ont pas de terme de Brinkman dans $A$ : elles n'entrent pas dans la somme. On dérive le critère *discret*, celui que le test de Taylor vérifie.
3. **Lien avec le continu.** Sur $K$, $\int_Ku_1^2\approx h^2\,\frac{U_w^2+U_e^2}{2}$ et $\int_Ku_2^2\approx h^2\,\frac{U_s^2+U_n^2}{2}$, donc $\frac{h^2}{2}\sum_fU_f^2\approx\int_K|u|^2$ et

$$
\frac{\partial\Phi_h}{\partial\rho_K}\approx\int_K\tfrac12\,\alpha_q'(\rho)\,|u|^2\,dx ,
$$

  qui est la dérivée continue $\tfrac12\alpha_q'(\rho)|u|^2$ intégrée sur la maille.

**En pratique**, le gradient se calcule en $O(N)$ opérations à partir de $U$ : pour chaque maille, on somme les carrés des vitesses de ses faces intérieures et on multiplie par $\tfrac14\alpha_q'(\rho_K)h^2$.

### 3.5 Signe du gradient et contrainte de volume

Comme $\alpha_q'<0$ et $\sum_fU_f^2\ge0$ :

$$
\frac{\partial\Phi_h}{\partial\rho_K}\le0,
$$

avec une inégalité stricte dès qu'une vitesse de face de $K$ est non nulle, ce qui est le cas générique, car le terme de Brinkman freine sans jamais arrêter complètement l'écoulement. Ajouter du fluide fait toujours baisser la dissipation, comme l'annonçait la monotonie du §2.6.

**Conséquence : la contrainte de volume est active.** Soit $\rho^\star$ optimal avec $\sum_K\rho^\star_K<\gamma N$. On peut augmenter un $\rho_K<1$ sans sortir de $\mathcal A_h$. Si le gradient y est strictement négatif, $\Phi_h$ diminue strictement, ce qui contredit l'optimalité. Donc, à l'optimum, $\sum_K\rho_K=\gamma N$. L'optimiseur travaille en pratique sur $\lbrace0\le\rho\le1,\ \sum_K\rho_K=\gamma N\rbrace$.

### 3.6 Coût comparé d'un gradient

| méthode | systèmes à résoudre par gradient | grille $60\times60$ |
|---|---|---|
| sensibilités | $N$ (un par $\rho_K$) | $3600$ |
| état adjoint, cas général | $1$ (matrice $M^\top=M$) | $1$ |
| ici (adjoint $=(0,-P)$) | $0$ | $0$ |

---

## 4. Cas simple : canal plan en 1D

### 4.1 Réduction des équations

On considère un canal infini dans la direction $x$, de section $y\in(0,1)$. La densité ne dépend que de $y$, et on cherche un écoulement établi $u=(u(y),0)$.

- **Continuité.** $\operatorname{div}u=\partial_xu(y)+\partial_y0=0$ : elle est automatiquement satisfaite.
- **Équation en $y$.** $-\mu\Delta0+\alpha_q\cdot0+\partial_yp=0$, donc $p=p(x)$.
- **Équation en $x$.** $-\mu u''(y)+\alpha_q(\rho(y))\,u(y)+p'(x)=0$, c'est-à-dire

$$
\underbrace{p'(x)}_{\text{ne dépend que de }x}=\underbrace{\mu u''(y)-\alpha_q(\rho(y))\,u(y)}_{\text{ne dépend que de }y}.
$$

  Les deux membres sont donc égaux à une même constante, que l'on note $-G$ : $G=-p'(x)>0$ est la **perte de charge** par unité de longueur.

On obtient

$$
-\mu u''+\alpha_q(\rho)\,u=G,\qquad u(0)=u(1)=0,\qquad\int_0^1u\,dy=Q .
$$

$G$ est inconnu : il est fixé par le débit imposé $Q$.

### 4.2 $G$ est le multiplicateur de la contrainte de débit

On minimise l'énergie par unité de longueur $E(v)=\tfrac12\int_0^1(\mu v'^2+\alpha_qv^2)$ sous les contraintes $\int_0^1v=Q$ et $v(0)=v(1)=0$. Avec le lagrangien $E(v)-G\big(\int_0^1v-Q\big)$, la variation dans une direction $w$ (avec $w(0)=w(1)=0$) donne

$$
\int_0^1(\mu u'w'+\alpha_quw)-G\int_0^1w=0
\ \xrightarrow{\text{IPP}}\
\int_0^1\big(-\mu u''+\alpha_qu-G\big)\,w=0\quad\forall w,
$$

d'où $-\mu u''+\alpha_qu=G$. La perte de charge est bien le multiplicateur du débit. C'est le pendant 1D du « la pression est le multiplicateur de $\operatorname{div}v=0$ ».

**Puissance.** On multiplie l'équation par $u$ et on intègre par parties (les termes de bord sont nuls) :

$$
\int_0^1(\mu u'^2+\alpha_qu^2)=G\int_0^1u=Q\,G .
$$

La puissance dissipée vaut $2E=QG$ : débit × perte de charge.

### 4.3 Discrétisation : d'où vient le « 3 »

On prend $n$ mailles de taille $h=1/n$, de centres $y_j=(j-\tfrac12)h$, avec $U_j\approx u(y_j)$ et $\rho_j$ constant par maille.

```
 paroi                                                    paroi
   |    •     |    •     |    •     |  ...  |    •     |
   |   U_1    |   U_2    |   U_3    |       |   U_n    |
   |<-h/2->   |<-- h --->|
  y=0                                                    y=1
```

On discrétise directement l'énergie.

- **Terme visqueux.** Entre deux centres voisins, $u'\approx(U_{j+1}-U_j)/h$ sur une longueur $h$, ce qui donne $\mu\frac{(U_{j+1}-U_j)^2}{h^2}\,h=\frac{\mu}{h}(U_{j+1}-U_j)^2$. Entre la paroi ($u=0$) et $U_1$, la distance n'est que $h/2$ : $\mu\big(\frac{U_1-0}{h/2}\big)^2\frac h2=\frac{2\mu}{h}U_1^2$. Même chose en haut. Au total :

$$
\int_0^1\mu u'^2\approx\frac{\mu}{h}\Big[2U_1^2+\sum_{j=1}^{n-1}(U_{j+1}-U_j)^2+2U_n^2\Big]=\frac{\mu}{h}\,U^\top TU .
$$

  On lit les coefficients de $T$ en développant :
  - $U_1^2$ apparaît dans $2U_1^2$ et dans $(U_2-U_1)^2$, d'où $T_{11}=2+1=3$ ;
  - un $U_j$ intérieur apparaît dans deux différences, d'où $T_{jj}=2$ ;
  - le double produit $-2U_jU_{j+1}$ donne $T_{j,j+1}=T_{j+1,j}=-1$.

$$
T=\begin{pmatrix}3&-1&&&\\-1&2&-1&&\\&\ddots&\ddots&\ddots&\\&&-1&2&-1\\&&&-1&3\end{pmatrix}.
$$

- **Terme de Brinkman.** $\int_0^1\alpha_qu^2\approx\sum_jh\,\alpha_q(\rho_j)\,U_j^2=U^\top\big(h\operatorname{diag}(\alpha_q(\rho_j))\big)U$.
- **Débit.** $\int_0^1u\approx h\sum_jU_j=BU$, avec $B=h\,(1,\dots,1)$ (règle du point milieu).

**Autre lecture du « 3 » : la maille fantôme.** Sur la ligne $1$, le stencil $-U_0+2U_1-U_2$ fait intervenir une valeur fictive $U_0$ en $y_0=-h/2$. On impose que l'interpolation linéaire entre $U_0$ et $U_1$ s'annule à la paroi : $U_0=-U_1$. Alors $-U_0+2U_1-U_2=3U_1-U_2$.

### 4.4 Le même système de point selle

Le problème discret est $\min\tfrac12U^\top AU$ sous $BU=Q$, avec

$$
A=\frac{\mu}{h}\,T+h\,\operatorname{diag}\big(\alpha_q(\rho_j)\big),\qquad B=h\,(1,\dots,1).
$$

Ses conditions d'optimalité forment le même système de point selle qu'en 2D, avec $f=0$, $g_h=Q$ et **une seule contrainte** :

$$
\begin{pmatrix}A&B^\top\\B&0\end{pmatrix}\begin{pmatrix}U\\P\end{pmatrix}=\begin{pmatrix}0\\Q\end{pmatrix}.
$$

**Pourquoi $P=-G$.** La ligne $j$ s'écrit $\frac{\mu}{h}(TU)_j+h\,\alpha_q(\rho_j)U_j+hP=0$. En divisant par $h$ :

$$
-\mu\,\frac{U_{j-1}-2U_j+U_{j+1}}{h^2}+\alpha_q(\rho_j)\,U_j=-P ,
$$

qui discrétise $-\mu u''+\alpha_qu=G$ à condition que $P=-G$.

**Plus de piège.** $B^\top=h\mathbf 1$ est injective ($P$ est un scalaire, unique) et $\operatorname{Im}B=\mathbb R$ (tout débit $Q$ est admissible). $A$ est SDP pour la même raison qu'en 2D.

**Lien avec la grille MAC.** Les $U_j$ sont exactement les $u_1$ d'une colonne de faces verticales. Si $\rho$ ne dépend que de $y$, les deux mailles voisines d'une face verticale ont la même densité, et $D_{ff}=h^2\alpha_q(\rho_j)$. Pour un écoulement établi, les deux voisins horizontaux valent $U_f$, et le stencil 2D se simplifie : $4U_f-U_f-U_f-U_N-U_S=2U_f-U_N-U_S$ à l'intérieur, et $5U_f-2U_f-U_N=3U_f-U_N$ contre une paroi. On retrouve la matrice $T$. Le cas 1D est donc une tranche du schéma 2D, et un bon premier test du futur code 2D.

### 4.5 Le gradient en 1D

$D=h\operatorname{diag}(\alpha_q(\rho_j))$ : $\rho_j$ n'intervient que dans le coefficient $(j,j)$, sans moyenne, car $U_j$ est au centre de la maille. Donc $\dfrac{\partial A}{\partial\rho_j}=h\,\alpha_q'(\rho_j)\,e_je_j^\top$ et, par le même raisonnement qu'au §3 (l'adjoint vaut toujours $(0,-P)$) :

$$
\boxed{\ \frac{\partial\Phi_h}{\partial\rho_j}=\frac12\,U^\top\frac{\partial A}{\partial\rho_j}\,U=\frac12\,\alpha_q'(\rho_j)\,h\,U_j^2\ }
$$

C'est la fonction `gradient` de [canal1d.py](../simple1d/canal1d.py).

### 4.6 Puissance discrète : $2\Phi_h=QG_h$

Avec $f=0$ et $g_h=Q$, l'identité du §2.6 donne

$$
2\Phi_h=U^\top AU=-U^\top B^\top P=-(BU)\,P=-Q\,P=Q\,G_h .
$$

C'est exactement l'identité continue $2E=QG$ du §4.2 : le schéma conserve le bilan « puissance dissipée = débit × perte de charge ». Numériquement, $2\Phi_h$ et $QG_h$ coïncident à la précision machine (écart relatif $\sim10^{-16}$), y compris pour $\rho$ aléatoire.

### 4.7 Validation sur l'écoulement de Poiseuille : la solution discrète exacte

**Solution exacte.** Pour $\rho\equiv1$, on a $\alpha_q=0$ et $-\mu u''=G$, donc $u=\frac{G}{2\mu}y(1-y)$. Le débit vaut $\int_0^1u=\frac{G}{12\mu}=Q$, donc

$$
G=12\,\mu Q,\qquad u(y)=6Q\,y(1-y),\qquad u_{\max}=u(\tfrac12)=\tfrac32Q .
$$

**Solution discrète, calculée à la main.** On cherche $U_j=a\big(y_j(1-y_j)+b\big)$.

1. **Lignes intérieures.** La différence seconde est exacte sur les polynômes de degré 2 : $y_{j-1}(1-y_{j-1})-2y_j(1-y_j)+y_{j+1}(1-y_{j+1})=-2h^2$. La ligne $j$ donne donc $-\mu\,a(-2h^2)/h^2=2\mu a=G_h$.
2. **Paroi.** On impose $U_0=-U_1$, la formule étant prolongée en $y_0=-h/2$ :

$$
-\tfrac h2\big(1+\tfrac h2\big)+b=-\tfrac h2\big(1-\tfrac h2\big)-b
\ \Longrightarrow\ 2b=\tfrac h2\big(1+\tfrac h2\big)-\tfrac h2\big(1-\tfrac h2\big)=\tfrac{h^2}{2}
\ \Longrightarrow\ b=\tfrac{h^2}{4}.
$$

   Par symétrie, la paroi $y=1$ donne la même condition.
3. **Débit.** On a besoin de $h\sum_jy_j(1-y_j)$. On sait que $h\sum_jy_j=\tfrac12$ (le point milieu est exact pour une fonction affine), et un calcul direct donne

$$
h\sum_{j=1}^n y_j^2=h^3\sum_{j=1}^n\big(j-\tfrac12\big)^2=h^3\Big(\frac{n^3}{3}-\frac{n}{12}\Big)=\frac13-\frac{h^2}{12}.
$$

   Donc $h\sum_jy_j(1-y_j)=\tfrac16+\tfrac{h^2}{12}$, et la contrainte $BU=Q$ s'écrit

$$
a\Big(\frac16+\frac{h^2}{12}+\frac{h^2}{4}\Big)=\frac a6\,(1+2h^2)=Q
\quad\Longrightarrow\quad a=\frac{6Q}{1+2h^2}.
$$

**Résultat.**

$$
U_j=\frac{6Q}{1+2h^2}\Big(y_j(1-y_j)+\frac{h^2}{4}\Big),\qquad
G_h=2\mu a=\frac{12\,\mu Q}{1+2h^2}=12\,\mu Q\,\big(1-2h^2+O(h^4)\big).
$$

**Erreur.**

$$
U_j-u(y_j)=(a-6Q)\,y_j(1-y_j)+\frac{a\,h^2}{4}=\frac{6Q\,h^2}{1+2h^2}\Big(\frac14-2y_j(1-y_j)\Big).
$$

Comme $2y(1-y)\in[0,\tfrac12]$, on a $\big|\tfrac14-2y(1-y)\big|\le\tfrac14$, d'où

$$
\frac{\max_j|U_j-u(y_j)|}{u_{\max}}\le\frac{6Q\,h^2}{1+2h^2}\cdot\frac14\cdot\frac{1}{\tfrac32Q}=\frac{h^2}{1+2h^2}.
$$

C'est une **erreur d'ordre 2**. Elle ne vient pas des lignes intérieures, qui sont exactes sur les paraboles, mais de la paroi (le décalage $b=h^2/4$) et de la quadrature du débit (le $h^2/12$ du point milieu). Les valeurs mesurées collent à la borne :

| $n$ | $\max_j\vert U_j-u(y_j)\vert\,/\,u_{\max}$ | borne $h^2/(1+2h^2)$ | $G_h$ (exact : $2{,}4$) |
|---:|---:|---:|---:|
| 10 | $9{,}61\times10^{-3}$ | $9{,}80\times10^{-3}$ | $2{,}352941$ |
| 20 | $2{,}48\times10^{-3}$ | $2{,}49\times10^{-3}$ | $2{,}388060$ |
| 40 | $6{,}23\times10^{-4}$ | $6{,}24\times10^{-4}$ | $2{,}397004$ |
| 80 | $1{,}56\times10^{-4}$ | $1{,}56\times10^{-4}$ | $2{,}399250$ |
| 160 | $3{,}91\times10^{-5}$ | $3{,}91\times10^{-5}$ | $2{,}399813$ |
| 320 | $9{,}77\times10^{-6}$ | $9{,}77\times10^{-6}$ | $2{,}399953$ |
| 640 | $2{,}44\times10^{-6}$ | $2{,}44\times10^{-6}$ | $2{,}399988$ |

($\mu=1$, $Q=0{,}2$, erreur rapportée à $u_{\max}=\tfrac32Q$ ; le script, lui, divise par le maximum de $u$ sur la grille, ce qui change à peine les valeurs.) La borne n'est pas tout à fait atteinte, car le maximum de $|\tfrac14-2y(1-y)|$ est atteint en $y=0$, $\tfrac12$ et $1$, qui ne sont pas des centres de maille. Enfin, la formule $G_h=12\mu Q/(1+2h^2)$ coïncide avec la valeur calculée à la précision machine.

![Validation sur Poiseuille](../figures/canal1d_validation.png)

### 4.8 Test de Taylor

On fixe $\rho$ et une direction $\delta$. Par la formule de Taylor :

$$
j(\rho+t\delta)=j(\rho)+t\,\nabla j(\rho)\cdot\delta+\frac{t^2}{2}\,\delta^\top\nabla^2j(\rho)\,\delta+O(t^3).
$$

Le reste

$$
r(t)=\big|j(\rho+t\delta)-j(\rho)-t\,\nabla j\cdot\delta\big|
$$

se comporte donc ainsi :

- si le gradient est juste, $r(t)=\tfrac{t^2}{2}|\delta^\top\nabla^2j\,\delta|+O(t^3)$ : **pente 2** en échelle log-log ;
- si l'on utilise un gradient faux $\tilde g\ne\nabla j$, alors $r(t)\approx t\,|(\tilde g-\nabla j)\cdot\delta|$ pour $t$ petit : **pente 1**.

**Le palier aux petits $t$.** $j$ est calculé avec une erreur relative de l'ordre de $10^{-16}$. Comme $j\approx44$ ici, $r(t)$ ne peut pas descendre sous $\approx10^{-14}$–$10^{-13}$. C'est pourquoi la pente est ajustée sur $t\ge10^{-5}$ seulement.

Résultats pour $n=100$, $q=0{,}1$, $\rho\sim\mathcal U(0{,}2;0{,}8)$, $\delta\sim\mathcal U(-1;1)$. La dernière colonne est une expérience de contrôle avec un gradient volontairement faux de $1\,\%$ :

| $t$ | $r(t)$, gradient exact | $r(t)$, gradient $\times1{,}01$ |
|---:|---:|---:|
| $10^{-1}$ | $5{,}20\times10^{-1}$ | $5{,}21\times10^{-1}$ |
| $10^{-2}$ | $5{,}21\times10^{-3}$ | $5{,}28\times10^{-3}$ |
| $10^{-3}$ | $5{,}22\times10^{-5}$ | $5{,}88\times10^{-5}$ |
| $10^{-4}$ | $5{,}22\times10^{-7}$ | $1{,}19\times10^{-6}$ |
| $10^{-5}$ | $5{,}22\times10^{-9}$ | $7{,}18\times10^{-8}$ |
| $10^{-6}$ | $5{,}22\times10^{-11}$ | $6{,}71\times10^{-9}$ |
| $10^{-7}$ | $5{,}78\times10^{-13}$ | $6{,}67\times10^{-10}$ |
| $10^{-8}$ | $7{,}34\times10^{-14}$ | $6{,}67\times10^{-11}$ |

Avec le gradient exact, $r$ est divisé par $100$ quand $t$ est divisé par $10$ (pente 2), jusqu'au palier d'arrondi. Avec le gradient faux, la pente tombe à $1$ dès $t\approx10^{-4}$. Le test détecte donc une erreur de $1\,\%$ sans ambiguïté.

![Test de Taylor](../figures/canal1d_taylor.png)

---

## Récapitulatif des formules

| objet | 2D (grille MAC) | 1D (canal) |
|---|---|---|
| matrice $A$ | $\mu L_h+D$, $D_{ff}=h^2\frac{\alpha_q(\rho_K)+\alpha_q(\rho_L)}{2}$ | $\frac{\mu}{h}T+h\operatorname{diag}(\alpha_q(\rho_j))$ |
| contrainte $B$ | divergence discrète ($N$ lignes, rang $N-1$) | $h(1,\dots,1)$ (1 ligne) |
| multiplicateur | pression (à une constante près) | $P=-G$ (perte de charge) |
| critère | $\Phi_h=\frac12U^\top AU-f^\top U$ | $\Phi_h=\frac12U^\top AU=\frac12QG_h$ |
| adjoint | $(0,-P)$ | $(0,-P)$ |
| gradient | $\frac14\alpha_q'(\rho_K)h^2\sum_{f\subset\partial K}U_f^2$ | $\frac12\alpha_q'(\rho_j)hU_j^2$ |
| dérivée de $\alpha_q$ | $\alpha_q'(\rho)=-\bar\alpha\frac{q(1+q)}{(q+\rho)^2}<0$ | idem |
