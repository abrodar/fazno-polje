# Model A in model B faznega polja

Numerično reševanje dveh osnovnih modelov faznega polja v 2D, napisano v Fortranu:
**model A** (Allen–Cahn, neohranjeno fazno polje) in **model B** (Cahn–Hilliard, ohranjeno fazno polje).
Projektna naloga na Laboratoriju za fluidno dinamiko in termodinamiko (LFDT), Fakulteta za strojništvo, Univerza v Ljubljani.

![Model A in B iz istega začetnega pogoja](slike/primerjava_A_B.png)

## Enačbi

Oba modela izhajata iz istega funkcionala proste energije.

$$
\frac{\partial \phi}{\partial t} = \nabla^2 \phi + \phi - \phi^3 \qquad \text{(model A)}
$$

$$
\frac{\partial \phi}{\partial t} = \nabla^2 \left( -\nabla^2 \phi - \phi + \phi^3 \right) \qquad \text{(model B)}
$$

V modelu A se lahko $\phi$ v vsaki točki spreminja neodvisno, zato se povprečje $\langle\phi\rangle$ s časom spreminja.
V modelu B se $\phi$ lahko le prerazporeja po domeni, zato $\langle\phi\rangle$ ostane konstanten.

## Numerični model

| | |
|---|---|
| Domena | $0 \le x, y \le L$, $L = 80$ |
| Robni pogoji | periodični v $x$ in $y$ (navidezne točke) |
| Prostorska diskretizacija | centralne diference, $h = \Delta x = \Delta y = L/N$ |
| Časovna shema | eksplicitna Eulerjeva |
| Časovni korak | $\Delta t = 0.8 \cdot h^2/4$ (A), $\Delta t = 0.8 \cdot h^4/32$ (B), nato popravljen, da korak pade točno na $t_\mathrm{konec}$ |
| Model B | v dveh korakih: najprej $Z = -\nabla^2\phi - \phi + \phi^3$, nato $\partial\phi/\partial t = \nabla^2 Z$ |
| Število točk | $N = 100,\ 200,\ 400$ v vsaki smeri |

### Začetni pogoj

Gaussov šum s povprečjem $0$ in standardnim odklonom $\sigma = 0.001$, s fiksnim semenom (`12345`), zato je vsak zagon ponovljiv.

Šum se vedno izžreba na mreži $100 \times 100$. Na finejših mrežah se vsaka vrednost prepiše v blok
$g \times g$ točk, kjer je $g = N/100$. Tako vse tri mreže začnejo iz **istega** polja, razlike med njimi
pa izvirajo le iz mreže. Ostri robovi blokov izginejo v prvih nekaj korakih, ker kratke valove $\nabla^2$ hitro zgladi.

## Struktura

```
├── model_a.f90    model A (Allen–Cahn)
├── model_b.f90    model B (Cahn–Hilliard)
├── poročilo/      poročilo v LaTeX-u in PDF
└── slike/         slike za ta README
```

## Prevajanje in zagon

```bash
gfortran -O3 -march=native model_a.f90 -o model_a
./model_a
```

Za model B enako z `model_b.f90`. Velikost mreže se nastavi v izvorni kodi z `nx = ny = N + 2`
(dve dodatni navidezni točki za periodične robne pogoje); vse ostalo ($h$, $\Delta t$, število korakov, velikost blokov $g$) se izračuna samo.

Vsak zagon v trenutno mapo zapiše:

| Datoteka | Vsebina |
|---|---|
| `start.data` | začetno polje |
| `snap_a_1.data` … `snap_a_8.data` | model A pri $t = 1, 5, 10, 20, 50, 100, 250, 500$ |
| `snap_b_1.data` … `snap_b_8.data` | model B pri $t = 1, 5, 10, 20, 40, 50, 75, 100$ |

Vsaka datoteka je matrika $N \times N$ (vrstica = $y$, stolpec = $x$). Ker imajo vsi zagoni enaka imena datotek,
naj vsak teče v svoji mapi.

| Model | $N$ | $t_\mathrm{konec}$ | Število korakov |
|---|---|---|---|
| A | 100 / 200 / 400 | 500 | 3 907 / 15 625 / 62 500 |
| B | 100 / 200 / 400 | 100 | 9 766 / 156 250 / 2 500 000 |

Model B pri $N = 400$ teče približno četrt ure, vsi ostali zagoni v manj kot minuti.

## Rezultati na kratko

- **Model A:** iz šuma hitro nastanejo domene $\phi = \pm 1$, ki se debelijo. Ker $\langle\phi\rangle$ ni ohranjen, lahko ena faza povsem prevlada; pri tem semenu je do $t \approx 250$ celotno območje $\phi = +1$.
- **Model B:** nastane labirintna struktura iz obeh faz, ki se počasi debeli. $\langle\phi\rangle$ ostane ves čas $1.43 \cdot 10^{-5}$, obe fazi pa zavzemata približno polovico domene.
- **Konvergenca:** pri vsaki razpolovitvi $h$ se razlike med zaporednima mrežama zmanjšajo približno za faktor 4. Rešitvi pri $N = 200$ in $N = 400$ sta praktično enaki.

![Konvergenca modela A](slike/konvergenca_A.png)

![Konvergenca modela B](slike/konvergenca_B.png)

## Avtor

Aljaž Brodar
