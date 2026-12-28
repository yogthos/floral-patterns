# flower-patterns

A port of Lingdong Huang's ornamental pattern generator
([Filling Arbitrary Shapes with Non-Overlapping Procedural Floral
Patterns](https://media.mit.edu/projects/non-overlapping-floral-patterns/overview),
source `ornalt.dh` in
[dither-sketches](https://github.com/LingDong-/dither-sketches)) from the dh
scripting language to
[Jolt](https://github.com/jolt-lang/jolt), with the vectors rendered through
[slipstream](https://github.com/jlt-commons/slipstream) (Slughorn on the GPU).

![The window, with the three presets side by side](docs/screenshot.png)

Procedural vines, leaves, flowers and buds are grown over a relaxed Voronoi
diagram, clipped to any shape with holes, and drawn as resolution-independent
beziers.

![A ring-shaped clip shape](docs/ring.png)

## Running

```sh
jolt play                 # the window; R, space or a click deals a new seed
NREPL=1 jolt play         # the same, with an nREPL on 7888 beside the window
jolt capture              # one frame to target/capture.png, then quit
jolt test                 # 29 tests, including a Slughorn compile of every shape
jolt dist                 # standalone binary in target/
```

`jolt play` takes options:

```
--seed N          first seed (default 1)
--presets 1,2,3   presets to show, side by side
--width N         panel width in units (default 512)
--height N        panel height in units (default 512)
--samples N       sites per panel before clipping (default 200)
--spline KIND     hobby or natural (default hobby)
--clip PATH       EDN file with the clip shape: rings of [x y], outline first,
                  then holes (see examples/ring.edn)
--window-width N  window width in points (default 1280)
--port N          serve an nREPL on port N
--capture PATH    write the first settled frame as PPM and quit
--auto-quit-ms N  quit after N milliseconds
```

With the REPL running, the live window is a REPL value:

```clojure
(flower-patterns.main/regenerate!)                 ; new seed
(flower-patterns.main/set-seed! 42)
(swap! flower-patterns.main/state                  ; swap the clip shape, presets, size...
      (fn [st] (flower-patterns.main/deal (assoc st :presets [1] :options {:width 512 :height 512 :clip [[ ... ]]}))))
(glimmer.core/reload! flower-patterns.main/app)    ; after redefining a component
```

The window keeps the scene's aspect ratio, so its bounds are fixed when it
opens: resizing the window stretches the picture rather than re-laying it out.

## Requirements

- Jolt 0.8.26 or newer.
- slipstream with its native library built. `deps.edn` points at a checkout
  next to this one (`../jlt-commons/slipstream`); in that checkout run
  `jolt -P && jolt native` once. To use the published library instead, replace
  the `:local/root` dependency with the git coordinate from its README.

## Layout

| Namespace | What it is |
|---|---|
| `flower-patterns.geom` | Pure 2D geometry: vectors, polygon area and centroid, point-in-polygon, convex hull, dh-style half-open line and ray intersection, Bowyer-Watson Delaunay and Voronoi, Hobby and natural cubic splines, bezier paths. |
| `flower-patterns.pattern` | The generator as one pure function, `(generate opts)`: weighted Mitchell sampling, Voronoi, hull-based clipping, corner graph, force-based Lloyd relaxation, the spanning-forest walk that makes the vines, flower/bud/leaf/petal assignment, and the ornament geometry. |
| `flower-patterns.scene` | Pattern to slipstream shapes. |
| `flower-patterns.main` | The glimmer window, input, nREPL and `--capture`. |
| `flower-patterns.capture` | Writes a captured frame as PPM. |
| `flower-patterns.rng` | A seeded xorshift generator, so a seed fully determines a pattern. |

`generate` returns `{:vines :leaves :veins :flowers :buds :colors :scale :width
:height :plan}`. Vines, leaves and veins are paths (`{:start [x y] :segs
[[:l p] [:q c p] [:c c1 c2 p]] :closed?}`); flowers and buds are lists of
details `{:kind :petal|:stamen|:bud :rank :phase :path}`; `:plan` keeps the
sites, cells, corners, vine paths and per-site roles (`:flower`, `:bud`,
`:leaf` or `:petal`) for overlays and tests.

## How the scene is drawn

The original drew every leaf, petal and vein as its own filled-and-stroked
polygon. Slughorn fills with the non-zero winding rule, so the scene merges
what never overlaps in a way that matters: all leaves into one fill and one
outline, all veins into strokes, all vines into the two stroke passes. A merged
shape is chunked by a segment budget, because a shape's band data has to fit
Slughorn's 65535-texel header limit and a stroked spline expands into many
curves. Petals do overlap on purpose, with the covering order visible through
their outlines, so they are layered by rank instead: each rank is one fill
followed by one outline. A panel comes to roughly 45 shapes rather than a
thousand. `scene-test` compiles every shape through Slughorn to keep the
budget honest.

## Differences from the original

- The random stream differs (xorshift32 against dh's `rand.seed(0x5EED)`), so
  the patterns are variations on the original rather than reproductions.
- Two slips in `ornalt.dh` are not carried over: a `> 0` that starved corner
  0 of its site list, and an `exempt` list that was never filled.
- The relaxation refuses a step that would leave the clip shape. The original
  only pins corners whose Voronoi cell pokes outside, which lets a corner
  drift into a hole of a non-convex shape.
- Cells nothing of which survives the clip are dropped instead of producing
  NaN sites, and a flower with fewer than two usable ray directions is skipped
  instead of dividing by zero.
- Curves stay curves: the original flattened its beziers at `t += 0.05`
  because its rasteriser only took polylines. The one exception is the
  serrated rim of the second preset's leaf, which needs the per-sample maths.
- Pixel constants (petal widths, vein thresholds, stroke sizes) scale with
  the canvas, so a pattern looks the same at any size. At 512 they are the
  original's. Raise `--samples` with the canvas to keep the density.
- Strokes use round joins and caps.
- The typeface variant (`orntxt.dh`, which clips to a glyph outline) is not
  ported: slipstream does not expose glyph outlines. Any rings with holes
  work as a clip shape instead.

## Credit

The algorithm and the presets are Lingdong Huang's; see the
[MIT Media Lab project page](https://media.mit.edu/projects/non-overlapping-floral-patterns/overview)
and [lingdong/dither-sketches](https://github.com/LingDong-/dither-sketches)
(`ornalt.dh`, `orntxt.dh`). The dh `std/geom` semantics the port mirrors are
from [dither-lang](https://github.com/LingDong-/dither-lang).
