(ns flower-patterns.pattern
  "Port of Lingdong Huang's ornamental pattern generator (ornalt.dh).

  The pipeline, in the original's order:

  1. weighted Mitchell best-candidate sampling gives the sites; heavy sites
     come first so they claim the roomiest spots and later grow the flowers
  2. Voronoi cells, clipped to the shape with the hull-based approximation
  3. the corner graph: unique cell vertices, adjacency along cell rims, and
     which cells meet at each corner
  4. force-based Lloyd relaxation of the corners, boundary corners pinned
  5. a depth-first spanning-forest walk over the corners: the vines. A path
     that reaches an unassigned heavy site ends there in a flower
  6. buds at vine ends, leaves on cells with a vine edge, fallen petals for
     the rest
  7. geometry: splines for vines, bezier petals, leaves and stamens

  `generate` is pure; the same options give the same pattern. Two slips in the
  original are not carried over: a `> 0` that starved corner 0 of its site
  list, and an `exempt` list that was never filled."
  (:require [flower-patterns.geom :as g]
            [flower-patterns.rng :as rng]))

(def ^:private pi Math/PI)
(def ^:private half-pi (/ pi 2))
(def ^:private quarter-pi (/ pi 4))
(def ^:private corner-epsilon 1e-4)
(def ^:private heavy-weight 2.0)

(def presets
  "Which leaf, bud and flower to draw, and the colours, per preset. The
  original renders the three side by side."
  {1 {:leaf :leaf-01 :bud :bud-01 :flower :flower-01
      :colors {:leaf [0.7 0.9 0.8 1] :flower [1.0 0.5 0.4 1]}}
   2 {:leaf :leaf-02 :bud :bud-02 :flower :flower-02
      :colors {:leaf [0.6 0.7 0.5 1] :flower [1.0 0.8 0.4 1]}}
   3 {:leaf :leaf-03 :bud :bud-03 :flower :flower-03
      :colors {:leaf [0.6 0.9 0.8 1] :flower [1.0 0.7 0.8 1]}}})

(def shared-colors
  {:background [0 0 0 1] :outline [0 0 0 1] :vine [0.9 0.8 0.6 1]})

(def default-options
  {:seed 1 :preset 1 :width 512 :height 512 :samples 200 :clip :rect
   :relaxations 3 :spline :hobby})

;; ---------------------------------------------------------------- clip shape

(defn clip-shape
  "The clip shape as rings of doubles: `:rect` is the canvas, otherwise `clip`
  is a vector of rings, the outline first and then its holes."
  [clip width height]
  (if (= :rect clip)
    [[[0.0 0.0] [(double width) 0.0] [(double width) (double height)] [0.0 (double height)]]]
    (mapv (fn [ring] (mapv (fn [[x y]] [(double x) (double y)]) ring)) clip)))

(defn in-clip?
  "Parity of containment over every ring, so holes cut out (dh
  pt_in_clipshape)."
  [point contours]
  (odd? (count (filter #(g/pt-in-poly? point %) contours))))

;; ---------------------------------------------------------------- sampling

(defn- weights-for
  "The first tenth of the sites are heavy and grow into flowers."
  [n]
  (let [n-big (long (* n 0.1))]
    (vec (concat (repeat n-big heavy-weight) (repeat (- n n-big) 1.0)))))

(defn- bounding-box [contours]
  (reduce (fn [[x0 y0 x1 y1] [x y]]
            [(min x0 x) (min y0 y) (max x1 x) (max y1 y)])
          [##Inf ##Inf ##-Inf ##-Inf]
          (apply concat contours)))

(defn- poisson-sample
  "Mitchell's best candidate: for every site, keep the candidate that is
  farthest from all previous sites, distances being divided by the previous
  site's weight so heavy sites push their neighbours out."
  [r weights box in-clip?]
  (let [[x0 y0 x1 y1] box
        candidate (fn []
                    (loop [tries 0]
                      (let [p [(rng/uniform r x0 x1) (rng/uniform r y0 y1)]]
                        (if (or (in-clip? p) (>= tries 1000))
                          p
                          (recur (inc tries))))))
        sites (volatile! [])]
    (doseq [[k w] (map-indexed vector weights)]
      (let [best (volatile! nil)
            best-d (volatile! -1.0)]
        (dotimes [_ 16]
          (let [p (candidate)
                d (loop [j 0 d ##Inf]
                    (if (< j k)
                      (recur (inc j) (min d (/ (g/vdist p (nth @sites j)) (nth weights j))))
                      d))]
            (when (> d @best-d)
              (vreset! best-d d)
              (vreset! best p))))
        (vswap! sites conj @best)))
    @sites))

;; ---------------------------------------------------------------- clipping

(defn- clip-cell
  "Hull-based approximate clipping of one convex cell against the clip shape:
  `[hull mask]`, the mask marking vertices on the clip boundary (-1, immobile)
  with 0 for free ones. Nil when nothing of the cell survives.

  The hull is built from the cell vertices inside the shape, the shape's
  vertices inside the cell, and the edge intersections between the two."
  [cell contours in-clip?]
  (let [[keep isects]
        (reduce
          (fn [[keep isects] i]
            (let [p (nth cell i)
                  q (nth cell (mod (inc i) (count cell)))
                  [keep isects] (if (in-clip? p) [(conj keep p) isects] [keep isects])]
              (reduce (fn [[keep isects] ring]
                        (reduce (fn [[keep isects] k]
                                  (let [c (nth ring k)
                                        d (nth ring (mod (inc k) (count ring)))
                                        x (g/segment-intersection p q c d)
                                        inside (g/pt-in-poly? c cell)
                                        keep (cond-> keep inside (conj c) x (conj x))
                                        isects (cond-> isects inside (conj c) x (conj x))]
                                    [keep isects]))
                                [keep isects]
                                (range (count ring))))
                      [keep isects]
                      contours)))
          [[] []]
          (range (count cell)))
        hull (g/convex-hull keep)]
    (when (>= (count hull) 3)
      (let [on-boundary? (fn [v] (some #(< (g/vdist % v) corner-epsilon) isects))
            mask (mapv (fn [v] (if (on-boundary? v) -1 0)) hull)]
        [hull (if (every? #{-1} mask) (mapv (constantly 0) mask) mask)]))))

;; ---------------------------------------------------------------- corners

(defn- build-corners
  "The corner graph shared by the later steps.

  `:xs`     corner positions
  `:ns`     per corner, the adjacent corners along cell rims
  `:ss`     per corner, the sites (cell indices) that meet there
  `:celli`  per cell, the corner index of each vertex, or -1 on the boundary"
  [cells masks]
  (let [xs (volatile! [])
        ns (volatile! [])
        ss (volatile! [])
        celli (volatile! (vec (repeat (count cells) [])))
        lookup (fn [v]
                 (loop [k 0]
                   (let [found (nth @xs k nil)]
                     (cond
                       (nil? found) -1
                       (< (g/vdist found v) corner-epsilon) k
                       :else (recur (inc k))))))
        corner (fn [i j]
                 (if (neg? (nth (masks i) j))
                   -1
                   (let [v (nth (cells i) j)
                         idx (lookup v)]
                     (if (neg? idx)
                       (do (vswap! xs conj v)
                           (vswap! ns conj [])
                           (vswap! ss conj [])
                           (dec (count @xs)))
                       idx))))
        link (fn [a b]
               (when (and (<= 0 a) (<= 0 b))
                 (when-not (some #{b} (@ns a))
                   (vswap! ns update a conj b))))]
    (doseq [i (range (count cells))]
      (let [m (count (nth cells i))]
        (loop [j 0 previous (corner i (dec m))]
          (when (< j m)
            (let [current (corner i j)]
              (vswap! celli update i conj current)
              (when (<= 0 current) (vswap! ss update current conj i))
              (link previous current)
              (link current previous)
              (recur (inc j) current))))))
    {:xs @xs :ns @ns :ss @ss :celli @celli}))

(defn- relax
  "`iterations` rounds of force-based Lloyd relaxation on the corners. A
  corner whose Voronoi cell is not entirely inside the clip shape (which is
  the case for every corner on the convex hull, since their cells run out to
  the super-triangle) is pinned. The others get a pull toward their cell's
  centroid and a push away from every heavy site, so that the size contrast
  survives the averaging."
  [xs ss sites weights in-clip? iterations]
  (reduce (fn [xs _]
            (let [cells (g/voronoi xs)]
              (mapv (fn [i x]
                      (if-not (every? in-clip? (nth cells i))
                        x
                        (let [pull (g/vmul (g/v- (g/centroid (nth cells i)) x) 0.5)
                              push (reduce (fn [f si]
                                             (g/v+ f (g/vmul (g/v- x (nth sites si))
                                                             (* (- (nth weights si) 1.0) 0.1))))
                                           pull
                                           (nth ss i))
                              moved (g/v+ x push)]
                          ;; a non-convex clip can sit between a corner and its
                          ;; cell's centroid: never step out of the shape
                          (if (in-clip? moved) moved x))))
                    (range (count xs))
                    xs)))
          xs
          (range iterations)))

;; ---------------------------------------------------------------- vines

;; A path is a vector of node codes: a corner index (>= 0), or a flower site
;; encoded as -2-si (< -1). The site marker is always the first or the last
;; element. -1 never appears in a path; it is the "no previous node" code.
(defn- site-index [code] (- -2 code))

(defn- farthest-vertex
  "The cell vertex farthest from the line through `p0` and `p1`, skipping the
  two rim vertices `skip-a` and `skip-b`: `[distance index]`, index -1 when
  there is no other vertex."
  [cell skip-a skip-b p0 p1]
  (loop [k 0 dd 0.0 dk -1]
    (if (>= k (count cell))
      [dd dk]
      (if (or (= k skip-a) (= k skip-b))
        (recur (inc k) dd dk)
        (let [d (g/dist-to-line (nth cell k) p0 p1)]
          (if (> d dd)
            (recur (inc k) d k)
            (recur (inc k) dd dk)))))))

(defn- best-leaf-edge
  "Among a cell's rim segments that carry a vine, the one whose far vertex
  lies farthest from it: `[corner-a corner-b vertex-index]`, or nil."
  [cell rim xs qs]
  (let [m (count cell)]
    (loop [j 0 best nil md 0.0]
      (if (>= j m)
        best
        (let [a (nth rim j)
              b (nth rim (mod (inc j) m))]
          (if (or (neg? a) (neg? b) (not (some #{b} (nth qs a))))
            (recur (inc j) best md)
            (let [[dd dk] (farthest-vertex cell j (mod (inc j) m) (nth xs a) (nth xs b))]
              (if (and (<= 0 dk) (> dd md))
                (recur (inc j) [a b dk] dd)
                (recur (inc j) best md)))))))))

(defn- plan-forest
  "The spanning-forest walk, then buds and leaves for what is left.

  Returns `{:paths :ends :assign :visited}`: `ends` is the bud site of each
  path or -1; `assign` is, per site, `[]`, `[corner]` (flower or bud) or
  `[corner corner vertex]` (a leaf attached to that vine segment, pointing at
  that cell vertex)."
  [{:keys [xs ns ss celli]} cells sites weights]
  (let [visited (int-array (count xs))
        assign (volatile! (vec (repeat (count sites) [])))
        paths (volatile! [])
        point-of (fn [code]
                   (if (< code -1) (nth sites (site-index code)) (nth xs code)))
        flower-free? (fn [si]
                       (and (> (nth weights si) 1.0) (empty? (@assign si))))
        ;; the unassigned heavy site beyond `nbr`, if turning into it is gentle
        ;; enough: the vine ends there in a flower
        flower-beyond (fn [p1 p2 nbr]
                        (loop [k 0]
                          (if (>= k (count (nth ss nbr)))
                            -1
                            (let [si (nth (nth ss nbr) k)]
                              (if (and (flower-free? si)
                                       (< (Math/abs (g/turn-angle p1 p2 (nth sites si))) half-pi))
                                si
                                (recur (inc k)))))))
        walk (fn walk [path cur]
               (when (zero? (aget visited cur))
                 (vswap! path conj cur)
                 (aset visited cur 1)
                 (loop [i 0]
                   (when (< i (count (nth ns cur)))
                     (let [nbr (nth (nth ns cur) i)]
                       (if (pos? (aget visited nbr))
                         (recur (inc i))
                         ;; the first step of a fresh path goes anywhere; later
                         ;; steps take the first unvisited neighbour that turns
                         ;; within (-45deg, 90deg): the bias toward one side
                         (if (> (count @path) 1)
                           (let [angle (g/turn-angle (point-of (@path (- (count @path) 2)))
                                                     (nth xs cur)
                                                     (nth xs nbr))]
                             (if (and (> angle (- quarter-pi)) (< angle half-pi))
                               (let [bob (flower-beyond (nth xs cur) (nth xs nbr) nbr)]
                                 (if (= bob -1)
                                   (walk path nbr)
                                   (do (vswap! assign update bob conj nbr)
                                       (aset visited nbr 1)
                                       (vswap! path conj nbr)
                                       (vswap! path conj (- -2 bob)))))
                               (recur (inc i))))
                           (walk path nbr))))))))
        ;; new paths prefer to start at an unassigned heavy site, so heavy
        ;; sites become flowers
        heavy-start (fn []
                      (loop [i 0]
                        (if (>= i (count sites))
                          nil
                          (if-not (flower-free? i)
                            (recur (inc i))
                            (if-let [c (first (filter #(and (<= 0 %) (zero? (aget visited %)))
                                                       (nth celli i)))]
                              (do (vswap! assign update i conj c)
                                  [(- -2 i) c])
                              (recur (inc i)))))))
        fresh-start (fn []
                      (when-let [c (first (filter #(zero? (aget visited %)) (range (count xs))))]
                        [-1 c]))
        ;; branch off the oldest path that has an interior node with an
        ;; unvisited neighbour; a node branched from gets visited twice, which
        ;; later disqualifies it as a bud
        branch-start (fn []
                       (loop [k 0]
                         (if (>= k (count @paths))
                           nil
                           (let [p (nth @paths k)]
                             (if-let [found (loop [i 1]
                                              (if (>= i (dec (count p)))
                                                nil
                                                (if-let [nbr (first (filter #(zero? (aget visited %))
                                                                            (nth ns (nth p i))))]
                                                  [(nth p i) nbr]
                                                  (recur (inc i)))))]
                               found
                               (recur (inc k)))))))
        run-path (fn [prv cur]
                   (let [path (volatile! (if (= prv -1) [] [prv]))]
                     (walk path cur)
                     (when (> (count @path) 1)
                       (vswap! paths conj @path))))]
    (loop []
      (if-let [[from nbr] (branch-start)]
        (do (aset visited from (inc (aget visited from)))
            (run-path from nbr)
            (recur))
        (if-let [[prv cur] (or (heavy-start) (fresh-start))]
          (do (run-path prv cur)
              (recur))
          nil)))
    (let [;; a path ending on a corner that touches an unassigned heavy site
          ;; ends in that site's flower; otherwise try to plan a bud there
          [paths ends]
          (reduce (fn [[paths ends] path]
                    (let [e (peek path)
                          flower (when (<= 0 e) (first (filter flower-free? (nth ss e))))
                          path' (if flower
                                  (do (vswap! assign update flower conj e)
                                      (conj path (- -2 flower)))
                                  path)
                          last (peek path')
                          end (cond
                                (< last -1) -1
                                (> (aget visited last) 1) -1
                                :else
                                (let [p0 (point-of (nth path' (- (count path') 2)))
                                      p1 (nth xs last)
                                      [mi _]
                                      (reduce (fn [[mi ma] si]
                                                (if (seq (@assign si))
                                                  [mi ma]
                                                  (let [ang (Math/abs (g/turn-angle p0 p1 (nth sites si)))
                                                        area (Math/abs (g/poly-area (nth cells si)))]
                                                    (if (and (> area ma) (< ang half-pi))
                                                      [si area]
                                                      [mi ma]))))
                                              [-1 0.0]
                                              (nth ss last))]
                                  (when (<= 0 mi) (vswap! assign update mi conj last))
                                  mi))]
                      [(conj paths path') (conj ends end)]))
                  [[] []]
                  @paths)
          ;; leaves: for every cell still unassigned, the vine segment on its
          ;; rim whose far vertex is farthest from it
          qs (volatile! (vec (repeat (count xs) [])))
          link (fn [a b]
                 (when (and (<= 0 a) (<= 0 b))
                   (when-not (some #{b} (@qs a))
                     (vswap! qs update a conj b))))]
      (doseq [path paths]
        (doseq [[a b] (partition 2 1 path)]
          (link a b)
          (link b a)))
      (doseq [i (range (count cells))
              :when (empty? (@assign i))]
        (when-let [best (best-leaf-edge (nth cells i) (nth celli i) xs @qs)]
          (vswap! assign assoc i best)))
      {:paths paths :ends ends :assign @assign :visited visited})))

;; ---------------------------------------------------------------- ornaments
;;
;; An ornament detail is `{:kind :petal|:stamen|:bud :rank r :phase 0|1
;; :path p}`. Rank is its place in the stacking order of its flower or bud and
;; phase 0 marks details drawn just before the petal of the same rank (the
;; stamens), so overlapping parts keep their order when the scene batches them.

(defn- detail [kind rank phase path]
  {:kind kind :rank rank :phase phase :path path})

(defn- petal-path
  "A closed three-cubic petal from `q0` to `q1`, half as wide as `e` at the
  tip (dh make_petal)."
  [q0 q1 e]
  (let [e0.1 (g/vmul e 0.1)
        e0.3 (g/vmul e 0.3)
        c1 (g/v+ (g/vmul q0 0.7) (g/vmul q1 0.3) (g/vmul e 1.2))
        c2 (g/v+ q1 e)
        c3 (g/v+ (g/vmul q0 0.1) (g/vmul q1 0.9) e0.3)
        c4 (g/v+ q1 e0.1)
        c5 (g/v- q1 e0.1)
        c6 (g/v- (g/v+ (g/vmul q0 0.1) (g/vmul q1 0.9)) e0.3)
        c7 (g/v- q1 e)
        c8 (g/v- (g/v+ (g/vmul q0 0.7) (g/vmul q1 0.3)) (g/vmul e 1.2))]
    (g/path q0 [[:c c1 c2 c3] [:c c4 c5 c6] [:c c7 c8 q0]] true)))

(defn- stamens
  "Eight or twelve pins fanning out from the flower's base `q0` to little
  round heads scattered around the site `center`."
  [r q0 center spread radius n s]
  (mapv (fn [_]
          (let [a1 (rng/uniform r 0 (* 2 pi))
                r1 (rng/uniform r 0 spread)
                og (g/v+ center [(* (Math/cos a1) r1) (* (Math/sin a1) r1)])
                a2 (Math/atan2 (- (og 1) (q0 1)) (- (og 0) (q0 0)))
                head (mapv (fn [k]
                             (let [a (+ (* (- (/ k 9.0) 0.5) (* 1.6 pi)) a2)]
                               (g/v+ og [(* (Math/cos a) radius) (* (Math/sin a) radius)])))
                           (range 10))]
            (g/path q0 (mapv (fn [p] [:l p]) head) true)))
        (range n)))

(defn- cast-rays
  "Shoot `n` rays from `q0`, the ith at `(angle-fn i)`, into `cell` and keep
  the hits farther than `min-length`, in ray order. A ray that misses the cell
  counts as one unit long, as in the original."
  [q0 cell n angle-fn min-length]
  (->> (range n)
       (keep (fn [i]
               (let [ang (angle-fn i)
                     dir [(Math/cos ang) (Math/sin ang)]
                     q2 (or (g/ray-polygon q0 (g/v+ q0 dir) cell) (g/v+ q0 dir))]
                 (when (> (g/vdist q2 q0) min-length) q2))))
       vec))

(defn- flower-01
  "A half-fan of up to eight petals opening away from the vine corner, with
  eight stamens dropped in before the middle petal."
  [r p0 p1 cell s]
  (let [dp (g/v- p1 p0)
        q0 (g/v+ (g/vmul p0 0.7) (g/vmul p1 0.3))
        sz (g/vmag dp)
        ang0 (Math/atan2 (dp 1) (dp 0))
        hits (cast-rays q0 cell 32 (fn [i] (+ (* (- (/ i 31.0) 0.5) pi) ang0)) sz)
        vs (if (> (count hits) 2) (subvec hits 1 (dec (count hits))) hits)]
    (if (< (count vs) 2)
      []
      (let [order (rng/rand-shuffle r (range (count vs)))
            nn (min (count vs) 8)
            mid (quot nn 2)]
        (mapcat (fn [i]
                  (let [idx (nth order i)
                        t (/ (double idx) (double (dec (count vs))))
                        ti (/ (double i) (double nn))
                        sh (if (> i mid) 0.3 0.1)
                        q1 (g/v+ q0 (g/vmul (g/v- (nth vs idx) q0) (- 1.0 sh (* ti 0.1))))
                        e (g/vmul (g/vnorm (g/vperp (g/v- q1 q0)))
                                  (* sz (+ (* (Math/sin (* t pi)) 0.1) 0.2)))]
                    (concat (when (= i mid)
                              (map #(detail :stamen i 0 %)
                                   (stamens r q0 p1 (* sz 0.4) (* 3 s) 8 s)))
                            [(detail :petal i 1 (petal-path q0 q1 e))])))
                (range nn))))))

(defn- round-flower
  "The shape shared by flower-02 and flower-03: twelve jittered rays all
  around, then up to twelve petals in random order, the stamens going in just
  before the last one. `length` and `width` size a petal from the raw ray
  length, the average ray length and the petal's turn `ti`."
  [r p0 p1 cell s length width]
  (let [sz (g/vmag (g/v- p1 p0))
        q0 (g/v+ (g/vmul p0 0.1) (g/vmul p1 0.9))
        hits (cast-rays q0 cell 12
                        (fn [i] (+ (* (/ i 11.0) (* 2 pi)) (rng/uniform r -0.05 0.05)))
                        (* sz 0.5))]
    (if (< (count hits) 2)
      []
      (let [avgl (/ (reduce + 0 (map #(g/vdist % q0) hits)) (count hits))
            order (rng/rand-shuffle r (range (count hits)))
            nn (min (count hits) 12)]
        (mapcat (fn [i]
                  (let [idx (nth order i)
                        ti (/ (double i) (double nn))
                        raw (g/v- (nth hits idx) q0)
                        l (length (g/vmag raw) avgl ti)
                        q1 (g/v+ q0 (g/vmul (g/vnorm raw) l))
                        e (g/vmul (g/vnorm (g/vperp (g/v- q1 q0))) (width l avgl))]
                    (if (= i (dec nn))
                      (concat (map #(detail :stamen i 0 %)
                                   (stamens r q0 p1 (* sz 0.3) (* 3 s) 12 s))
                              [(detail :petal i 1 (petal-path q0 q1 e))])
                      [(detail :petal i 1 (petal-path q0 q1 e))])))
                (range nn))))))

(defn- flower-02 [r p0 p1 cell s]
  (round-flower r p0 p1 cell s
                (fn [raw avgl _ti] (+ (* raw 0.5) (* avgl 0.3)))
                (fn [_l avgl] (* avgl 0.13))))

(defn- flower-03 [r p0 p1 cell s]
  (round-flower r p0 p1 cell s
                (fn [raw avgl ti] (* (+ (* raw 0.5) (* avgl 0.4))
                                     (+ (* (- 1.0 ti) 0.5) 0.5)))
                (fn [l _avgl] (* l 0.4))))

(defn- bud-angle [p0 p1]
  (Math/atan2 (- (p1 1) (p0 1)) (- (p1 0) (p0 0))))

(defn- bud-01
  "Two overlapping little ellipses at the vine end."
  [p0 p1 s]
  (let [th (bud-angle p0 p1)
        at (fn [cx cy rx ry]
             (g/ellipse-path (g/v+ p1 (g/vrot [(* cx s) (* cy s)] th))
                             (* rx s) (* ry s) th))]
    [(detail :bud 0 1 (at 1.8 0.0 7.2 6.3))
     (detail :bud 1 1 (at 3.6 -1.8 9.0 6.3))]))

(defn- bud-02
  "A small bulb on the vine tip with three slim petals under it."
  [r p0 p1 s]
  (let [d (g/vmul (g/v- p1 p0) 0.3)
        e (g/vmul (g/vperp d) 1.5)
        tip (g/v+ p0 d)
        bulb (g/path p0 [[:q (g/v- tip e) tip] [:q (g/v+ tip e) p0]] true)
        petals (mapv (fn [i]
                       (let [d (g/vrot (g/v- p1 p0) (* (- i 1) 0.35))
                             e (g/vmul (g/vnorm (g/vperp d)) (* 3.0 s))]
                         (detail :petal i 1 (petal-path p0 (g/v+ p0 d) e))))
                     (range 3))]
    {:flowers petals :buds [(detail :bud 0 1 bulb)]}))

(defn- bud-03
  "A flower-coloured head with two sepals laid over it."
  [p0 p1 s]
  (let [e (g/vmul (g/vnorm (g/vperp (g/v- p1 p0))) (* 20 s))
        q0 (g/v- p1 (g/vmul (g/vnorm (g/v- p1 p0)) (* 15 s)))
        head (detail :petal 0 1 (g/ellipse-path p1 (* 8 s) (* 7 s) (bud-angle p0 p1)))
        sepals (mapv (fn [i]
                       (let [q3 (g/v+ p1 (g/vmul e (- i 0.5)))
                             q1 (g/v+ (g/vmul q0 0.7) (g/vmul q3 0.3))
                             q2 (g/v+ (g/vmul q0 0.3) (g/vmul q3 0.7))
                             d (g/vmul (g/vperp (g/v- q3 q0)) 0.25)]
                         (detail :bud i 1
                                 (g/path q0 [[:c (g/v- q1 d) (g/v- q2 (g/vmul d 0.65)) q3]
                                              [:c (g/v+ q2 (g/vmul d 0.65)) (g/v+ q1 d) q0]]
                                         true))))
                     (range 2))]
    {:flowers [head] :buds sepals}))

(defn- leaf-frame
  "The landmarks of the dh leaves: `q0` the middle of the vine segment, `q1`
  halfway from it to the site `q2`, and `d`, half the segment's length (at
  least 15% of the leaf, measured from `q0` to the far cell vertex `p3`),
  widened by 1.3 to bow the flanks outward."
  [p0 p1 p2 p3]
  (let [q0 (g/vmul (g/v+ p0 p1) 0.5)
        q1 (g/vmul (g/v+ q0 p2) 0.5)
        l (g/vdist p3 q0)
        d0 (g/vmul (g/v- p1 p0) 0.5)
        d (if (< (g/vmag d0) (* l 0.15)) (g/vmul (g/vnorm d0) (* l 0.15)) d0)]
    {:d (g/vmul d 1.3) :q0 q0 :q1 q1 :q2 p2}))

(defn- leaf-flanks
  "The two cubic flanks of a leaf, base to tip and back: `[[q0 c1 c2 q3]
  [q3 c2' c1' q0]]`."
  [{:keys [d q0 q1 q2]} q3]
  [[q0 (g/v- q1 d) (g/v- q2 (g/vmul d 0.65)) q3]
   [q3 (g/v+ q2 (g/vmul d 0.65)) (g/v+ q1 d) q0]])

(defn- sample-cubic
  "The dh flattening of a cubic: 21 points at t = 0, 0.05, ..., 1."
  [segment]
  (mapv #(g/cubic-point segment (/ % 20.0)) (range 21)))

(defn- leaf-veins
  "The midrib and its short side veins, only on leaves big enough to carry
  them. The thresholds are areas on the original 512px canvas."
  [pts0 frac vein-area midrib-area]
  (let [n (count pts0)
        pts1 (mapv (fn [i] (g/v+ (g/vmul (pts0 i) 0.6) (g/vmul (pts0 (- n 1 i)) 0.4)))
                   (range (long (* n frac))))
        larea (Math/abs (g/poly-area pts0))
        veins (->> (range 3 (- (count pts1) 3) 3)
                   (map (fn [i]
                          (let [t (+ (* (/ (double i) (count pts1)) 0.7) 0.3)
                                j (long (* n 0.5 t))
                                edge (if (bit-and (quot (- i 3) 3) 1)
                                       (pts0 j)
                                       (pts0 (- n 1 j)))]
                            (g/polyline-path [(pts1 i)
                                              (g/v+ (g/vmul edge 0.7) (g/vmul (pts1 i) 0.3))]
                                             false))))
                   (filter (fn [_] (> larea vein-area)))
                   vec)]
    (if (> larea midrib-area)
      (conj veins (g/polyline-path pts1 false))
      veins)))

(defn- leaf-01
  "A plain bezier leaf with a midrib and side veins."
  [p0 p1 p2 p3 _cell s]
  (let [{:keys [q0 q2] :as f} (leaf-frame p0 p1 p2 p3)
        q3 (g/vmul (g/v+ p2 p3) 0.5)
        flanks (leaf-flanks f q3)
        pts0 (into (sample-cubic (first flanks)) (sample-cubic (second flanks)))]
    {:leaf (g/bezier-path flanks)
     :veins (leaf-veins pts0 0.42 (* 400 s s) (* 100 s s))}))

(defn- leaf-02
  "A longer leaf with a jittered, serrated rim, drawn as a polyline."
  [p0 p1 p2 p3 _cell s]
  (let [{:keys [q0 q2] :as f} (leaf-frame p0 p1 p2 p3)
        q3 (g/v+ (g/vmul p2 0.3) (g/vmul p3 0.7))
        flanks (leaf-flanks f q3)
        pts0 (into (sample-cubic (first flanks)) (sample-cubic (second flanks)))
        n (count pts0)
        midrib (fn [i] (g/v+ (g/vmul (pts0 i) 0.6) (g/vmul (pts0 (- n 1 i)) 0.4)))
        pts1 (mapv midrib (range (long (* n 0.35))))
        m (count pts1)
        rim (mapv (fn [i]
                    (let [ii (if (< i (quot n 2)) i (- n 1 i))
                          j (min (dec m) (long (* (/ (double ii) (* n 0.5)) m)))
                          t (+ (* (Math/sin (* i 8)) 0.2) 1.2)]
                      (g/v+ (g/vmul (pts1 j) (- 1.0 t)) (g/vmul (pts0 i) t))))
                  (range n))]
    {:leaf (g/polyline-path rim true)
     :veins (leaf-veins pts0 0.35 (* 200 s s) (* 100 s s))}))

(defn- leaf-03
  "A six-curve leaf as wide as its cell, found by casting sideways from the
  site. No veins."
  [p0 p1 p2 p3 cell s]
  (let [q0 (g/vmul (g/v+ p0 p1) 0.5)
        q3 (g/v+ (g/vmul p2 0.3) (g/vmul p3 0.7))
        f (g/vnorm (g/vperp (g/v- q3 q0)))
        side (fn [dir]
               (g/v- (or (g/ray-polygon p2 (g/v+ p2 dir) cell) (g/v+ p2 dir))
                     (g/vmul dir (* 3 s))))
        q4 (side f)
        q5 (side (g/vmul f -1.0))
        q6 (g/vmul (g/v+ q4 q0 p2 q0) 0.25)
        q7 (g/vmul (g/v+ q5 q0 p2 q0) 0.25)
        q8 (g/vmul (g/v+ p0 q0) 0.5)
        q9 (g/vmul (g/v+ p1 q0) 0.5)
        bulge (fn [a b t]
                (g/v+ (g/vlerp a b t) (g/vmul (g/vperp (g/v- b a)) (* 0.15 s))))]
    (g/bezier-path [[q0 q8 (bulge q8 q4 0.5) q4]
                    [q4 (bulge q4 q6 0.3) (bulge q4 q6 0.6) q6]
                    [q6 (bulge q6 q3 0.3) (bulge q6 q3 0.6) q3]
                    [q3 (bulge q3 q7 0.3) (bulge q3 q7 0.6) q7]
                    [q7 (bulge q7 q5 0.3) (bulge q7 q5 0.6) q5]
                    [q5 (bulge q5 q9 0.5) q9 q0]])))

(defn- fallen-petal
  "A lone petal lying on a cell nothing else could claim."
  [r site s]
  (let [raw [(rng/uniform r -1.0 1.0) (rng/uniform r -1.0 1.0)]
        d (if (< (g/vmag raw) 1e-6)
            [(* 8 s) 0.0]
            (g/vmul (g/vnorm raw) (* 8 s)))]
    (detail :petal 0 1 (petal-path (g/v- site d) (g/v+ site d)
                                   (g/vmul (g/vperp d) (/ 1.5))))))

;; ---------------------------------------------------------------- generate

(defn- spline-for
  [kind]
  (case kind
    :hobby #(g/hobby-spline % 1.0)
    :natural g/natural-cubic-spline
    (throw (ex-info "unknown :spline" {:spline kind}))))

(defn- make-flower
  "The flowers of a preset, called once per flower site with the adjacent
  vine corner `p0`, the site `p1` and its cell."
  [preset r p0 p1 cell s]
  (case (:flower (presets preset))
    :flower-01 (flower-01 r p0 p1 cell s)
    :flower-02 (flower-02 r p0 p1 cell s)
    :flower-03 (flower-03 r p0 p1 cell s)))

(defn- make-bud
  "The bud of a preset at the end of a vine: `{:flowers [...] :buds [...]}`,
  since some buds add to the flower layer too."
  [preset r p0 p1 s]
  (case (:bud (presets preset))
    :bud-01 {:flowers [] :buds (bud-01 p0 p1 s)}
    :bud-02 (bud-02 r p0 p1 s)
    :bud-03 (bud-03 p0 p1 s)))

(defn- make-leaf
  "A leaf in cell `cell`, attached to the vine segment `p0`→`p1`, pointing at
  cell vertex `p3`: `{:leaf path :veins [path ...]}`."
  [preset p0 p1 p2 p3 cell s]
  (case (:leaf (presets preset))
    :leaf-01 (leaf-01 p0 p1 p2 p3 cell s)
    :leaf-02 (leaf-02 p0 p1 p2 p3 cell s)
    :leaf-03 {:leaf (leaf-03 p0 p1 p2 p3 cell s) :veins []}))

(defn generate
  "One ornament as pure data. Options (all optional):

    :seed         any long               :clip :rect, or a vector of rings
    :preset       1, 2 or 3                              (outline first, then holes)
    :width, :height  canvas in units     :relaxations 3
    :samples      site count before      :spline :hobby or :natural
                  clipping, 200

  Returns `{:vines :leaves :veins :flowers :buds :colors :scale :width
  :height :preset :seed :plan}`. Vines, leaves and veins are paths; flowers
  and buds are lists of layered details `{:kind :rank :phase :path}`. `:plan`
  keeps the sites, cells, corners, vine paths and per-site roles for overlays
  and tests. The original's pixel constants (petal widths, vein thresholds,
  stroke sizes) scale with the canvas so the pattern stays proportional at any
  size; at 512x512 they are the original's."
  [options]
  (let [{:keys [seed preset width height samples clip relaxations spline]}
        (merge default-options options)
        _ (when-not (presets preset)
            (throw (ex-info "unknown :preset" {:preset preset})))
        _ (when (or (not (pos? (long width))) (not (pos? (long height)))
                    (not (pos? (long samples))) (neg? (long relaxations)))
            (throw (ex-info ":width, :height and :samples must be positive and :relaxations non-negative"
                            {:width width :height height :samples samples :relaxations relaxations})))
        s (/ (+ (double width) (double height)) 1024.0)
        contours (clip-shape clip width height)
        _ (when (or (empty? contours) (not-every? #(>= (count %) 3) contours))
            (throw (ex-info "the clip shape needs at least one ring of at least three points"
                            {:clip clip})))
        in-clip? (fn [p] (in-clip? p contours))
        r (rng/rng seed)
        weights (weights-for samples)
        ;; 1. sites: candidates are sampled inside the shape already, but a
        ;; site can still fall outside after the retry budget, so filter again
        ;; and keep every site next to its weight
        sampled (poisson-sample r weights (bounding-box contours) in-clip?)
        picked (->> (map-indexed (fn [i p] (when (in-clip? p) [p (nth weights i)])) sampled)
                    (keep identity)
                    vec)
        sites (mapv first picked)
        weights (mapv second picked)
        ;; 2. cells, clipped; a cell nothing of which survives takes its site away
        rows (->> (map-indexed (fn [i cell]
                                 (when-let [[hull mask] (clip-cell cell contours in-clip?)]
                                   {:site (nth sites i) :weight (nth weights i)
                                    :cell hull :mask mask}))
                               (g/voronoi sites))
                  (keep identity)
                  vec)
        sites (mapv :site rows)
        weights (mapv :weight rows)
        cells (mapv :cell rows)
        ;; 3. corners
        graph (build-corners cells (mapv :mask rows))
        ;; 4. relaxation
        corners (relax (:xs graph) (:ss graph) sites weights in-clip? relaxations)
        cells (mapv (fn [cell rim]
                      (mapv (fn [v c] (if (neg? c) v (nth corners c))) cell rim))
                    cells
                    (:celli graph))
        sites (mapv g/centroid cells)
        ;; 5. and 6. the vines, then what grows where
        {:keys [paths ends assign]}
        (plan-forest (assoc graph :xs corners) cells sites weights)
        ;; 7. geometry
        spline-fn (spline-for spline)
        point-of (fn [code]
                   (if (< code -1) (nth sites (site-index code)) (nth corners code)))
        vines (mapv (fn [path end]
                      (let [pts (into (mapv point-of path)
                                      (when (<= 0 end) [(nth sites end)]))]
                        (g/path (first pts)
                                (mapv (fn [[_ c1 c2 p]] [:c c1 c2 p]) (spline-fn pts))
                                false)))
                    paths
                    ends)
        flowers (volatile! [])
        buds (volatile! [])
        leaves (volatile! [])
        veins (volatile! [])
        flower-sites (volatile! #{})
        ;; flowers where a path starts or ends at a heavy site, oriented from
        ;; the neighbouring corner
        _ (doseq [path paths]
            (doseq [[j code] (map-indexed vector path)]
              (when (< code -1)
                (let [si (site-index code)
                      ci (nth path (if (zero? j) 1 (dec j)))]
                  (vswap! flower-sites conj si)
                  (vswap! flowers into
                          (make-flower preset r (nth corners ci) (nth sites si) (nth cells si) s))))))
        _ (doseq [[i end] (map-indexed vector ends)
                  :when (<= 0 end)]
            (let [{f :flowers b :buds}
                  (make-bud preset r (nth corners (peek (nth paths i))) (nth sites end) s)]
              (vswap! flowers into f)
              (vswap! buds into b)))
        _ (doseq [i (range (count cells))
                  :when (= 3 (count (assign i)))]
            (let [[a b k] (assign i)
                  {leaf :leaf v :veins}
                  (make-leaf preset (nth corners a) (nth corners b) (nth sites i)
                             (nth (cells i) k) (nth cells i) s)]
              (vswap! leaves conj leaf)
              (vswap! veins into v)))
        _ (doseq [i (range (count cells))
                  :when (empty? (assign i))]
            (vswap! flowers conj (fallen-petal r (nth sites i) s)))
        roles (mapv (fn [i]
                      (cond
                        (@flower-sites i) :flower
                        (some #{i} ends) :bud
                        (= 3 (count (assign i))) :leaf
                        :else :petal))
                    (range (count cells)))]
    {:vines vines
     :leaves @leaves
     :veins @veins
     :flowers @flowers
     :buds @buds
     :colors (merge shared-colors (:colors (presets preset)))
     :scale s
     :width width
     :height height
     :preset preset
     :seed seed
     :plan {:sites sites :weights weights :cells cells :corners corners
            :paths paths :ends ends :roles roles}}))

(defn all-points
  "Every point of every path in a pattern, curves flattened, for checks."
  [pattern]
  (mapcat g/path-points
          (concat (:vines pattern)
                  (:leaves pattern)
                  (:veins pattern)
                  (map :path (:flowers pattern))
                  (map :path (:buds pattern)))))
