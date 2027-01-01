# Films of a design that grows

`caldera run problem.yaml --frames` saves every step of the optimizer. The scripts in this folder turn such a recording into a vertical clip (1080 x 1920, 30 pictures per second) or into GLB files for a web page.
Recordings, clips and GLB files go to `results/content/` and never into git. **Only our own examples are filmed.** Shapes from GE and SimJEB have a non-commercial license.

```bash
caldera run examples/heated_plate.yaml -o results/content/recordings/heated_plate --frames
python films/make.py plate_grows --look 0,150,330       # prepare it, and render three pictures to look at
python films/make.py plate_grows --ready                # all pictures, then the clip with and without words
python films/glb.py                                     # the engine mount in 20 steps, below 10 MB in all
```

| File | What it does |
|---|---|
| `surfaces.py` | densities of a step -> one closed surface |
| `scenes.py` | what is in each film: recording, view, colors, words, timeline |
| `film.py` | runs inside Blender: renders the pictures and joins them |
| `make.py` | one film from start to end, for the queue `break-testing/overnight.py` |
| `glb.py` | 20 steps for a page that scrolls through them |

What a picture shows, and what it does not:

- **The shape between the block and the design is not the optimizer's step itself.** Early steps are half dense everywhere, and whole regions have nearly the same density. Drawn as they are, large parts vanish and come back within a few pictures. So every picture also takes from the steps after it (`AHEAD` in `surfaces.py`: 80% from the next step, which itself has 80% from the one after it, and so on). The first step, the block, and the last one, the design, are not changed by this.
- **The shape weighs what the number says**, as long as it hangs together that way. If the part would fall into pieces, the surface moves outward until it is one piece again, and the shape is then heavier than the number. `scenes.py` prints by how much.
- **While a design grows, grams and temperatures are those of the optimizer**, on its coarse mesh. The finished part at the end has its own, from the check. The optimizer reads warmer, so the colors go over within half a second.
- **Everything is calculated, and nothing has been printed or measured.** The clips with words say so. The clips without words need that sentence in their description.
- The fonts come from Windows (Segoe UI), so `film.py` needs Windows as it is.
