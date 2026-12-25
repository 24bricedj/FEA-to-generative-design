# Ten other SimJEB designs under the same verifier

25 December 2026. The rule for choosing them (`simjeb_choice.py`) was committed before any result: all 380 designs but the winner, sorted by mass, in ten groups of 38, and
the middle one of each. None was exchanged. All ten could be checked.

Highest stress over GE's four load cases, in MPa. *Published* includes the rims of bolt holes and pin bores. *Verified* leaves out the 3 mm next to them, as for our own bracket
("at most", at places that settle). *Rises to* is the finest reading at sharp corners, where the stress has no end.

| Design | Type | Mass | Published | Our elements, same area as published | Verified: away from bolts | Verified: near bolts | Rises to | Limits of 706 and 600 |
|---|---|---|---|---|---|---|---|---|
| 21 | arch | 326 g | 1,066 | 1,832 | 1,714 | 1,179 | 2,375 | misses |
| 295 | beam | 425 g | 2,372 | 4,066 | nothing settles | nothing settles | 10,019 | misses |
| 374 | arch | 477 g | 2,160 | 4,956 | 1,268 | nothing settles | 4,446 | misses |
| 605 | butterfly | 530 g | 3,262 | 6,520 | 2,383 | 1,583 | – | misses |
| 454 | arch | 604 g | 765 | 1,846 | 10,828 ¹ | 661 | 1,608 | misses |
| 255 | flat | 706 g | 1,060 | 2,291 | 964 | 734 | – | misses |
| 416 | flat | 796 g | 1,450 | 2,884 | 2,183 | 1,232 | – | misses |
| 14 | butterfly | 945 g | 1,330 | 2,602 | 532 | 1,034 | 1,615 | misses |
| 291 | flat | 1149 g | 822 | 2,016 | 548 | 508 | – | **meets** |
| 180 | block | 1455 g | 301 | 577 | 455 | 293 | 664 | misses |

¹ A slit in the drawing, about 0.1 mm wide. This number means nothing; see `VERIFIER_FLAWS.md`, flaw 2.

## What this says

- **Their movements agree with ours, their peak stresses do not.** Our parts move 1.10 times as far as published (median of 40 load cases; 1.05 to 1.21). That fits: SimJEB used linear elements,
  which are too stiff, by 6 to 10% on our meshes of these parts.
- **The peak stress over the same area is 1.97 times the published one** (median; 1.18 to 2.52), on a single mesh of quadratic elements. Most of that sits at the rims of holes and in corners,
  where any finer mesh reads more. So this is not proof of an error of a factor of two.
- **Away from the holes the picture is mixed.** The verified value is above the published peak in designs 21, 416 and 180 and below it in 374, 605, 255, 14 and 291. In the latter
  the published peak probably sits at a hole rim or in a corner, but I have only their maxima, not the places.
- **One of ten meets the limits of our own bracket**: 291, with 1,150 g four times as heavy as ours. The published numbers point to another one: only 180 (301 MPa) stays below 706. On finer meshes 180 has a corner that rises to 664 and has no end.
- **Four of ten have sharp corners that decide the result** (295, 374, 14, 180), and 21 and 454 have them as well. Design 295 has them at every hot spot, so the verifier has no settled number for it.

## Limits of this comparison

- The loads are the ones recovered in Phase 8. SimJEB does not publish them.
- The surfaces were smoothed first, like the winner's. Meshes are 1.7 mm for light and up to 2.75 mm for heavy designs.
- A design that misses early is not searched to the end, so its true peak may be higher.
- The entrants did not design for these limits or this check, so "misses" is no verdict on their work.

Data: SimJEB (Whalen, Beyene, Mueller, 2021), surfaces from the authors' site, github.com/simjeb/simjeb.github.io. Neither the files nor pictures of the shapes are in this repository.
