(ns flower-patterns.geom
  "Pure 2D geometry on `[x y]` vectors of doubles.

  Polygon orientation follows the shoelace sign: counter-clockwise (positive
  area) is the exterior convention. Slughorn fills with the non-zero winding
  rule, so contours that must union where they overlap are normalised to
  positive area (`ccw`) before they reach the renderer.

  Delaunay/Voronoi follow the dh `std/geom` the original was written against:
  Bowyer-Watson over a super-triangle 20x the point cloud's extent, and the
  circumcentres of every triangle, super-triangle ones included, become cell
  vertices sorted by angle around their site. That is what gives sites on the
  convex hull cells reaching far outside the canvas, which the relaxation step
  relies on to recognise boundary corners.")

;; ---------------------------------------------------------------- vectors

(defn v+
  ([] [0.0 0.0])
  ([a] a)
  ([a b] [(+ (first a) (first b)) (+ (second a) (second b))])
  ([a b & more] (reduce v+ (v+ a b) more)))
(defn v- [[x0 y0] [x1 y1]] [(- x0 x1) (- y0 y1)])
(defn vmul [[x y] s] [(* x (double s)) (* y (double s))])
(defn vmag [[x y]] (Math/sqrt (+ (* x x) (* y y))))
(defn vdot [[x0 y0] [x1 y1]] (+ (* x0 x1) (* y0 y1)))
(defn vcross [[x0 y0] [x1 y1]] (- (* x0 y1) (* y0 x1)))
(defn vperp [[x y]] [(- y) x])
(defn vdist [a b] (vmag (v- a b)))
(defn vlerp [a b t] [(+ (* (first a) (- 1.0 (double t))) (* (first b) (double t)))
                     (+ (* (second a) (- 1.0 (double t))) (* (second b) (double t)))])
(defn vrot [[x y] angle]
  (let [c (Math/cos angle) s (Math/sin angle)]
    [(- (* x c) (* y s)) (+ (* x s) (* y c))]))

(defn vnorm
  "Unit vector in the direction of `v`; the zero vector stays zero rather than
  turning into NaN."
  [[x y :as v]]
  (let [m (vmag v)]
    (if (zero? m) [0.0 0.0] [(/ x m) (/ y m)])))

(defn turn-angle
  "Signed angle from the direction p0→p1 to p1→p2, in (-pi, pi]. Positive is a
  left turn in y-up coordinates."
  [p0 p1 p2]
  (let [a (v- p1 p0) b (v- p2 p1)]
    (Math/atan2 (vcross a b) (vdot a b))))

(defn vangle-between [v w]
  (Math/atan2 (- (* (second w) (first v)) (* (first w) (second v)))
              (+ (* (first v) (first w)) (* (second v) (second w)))))

;; ---------------------------------------------------------------- polygons

(defn poly-area
  "Twice-signed shoelace area halved: positive for counter-clockwise rings."
  [pts]
  (let [n (count pts)]
    (loop [i 0 acc 0.0]
      (if (>= i n)
        (* 0.5 acc)
        (let [[x0 y0] (nth pts i)
              [x1 y1] (nth pts (mod (inc i) n))]
          (recur (inc i) (+ acc (- (* x0 y1) (* x1 y0)))))))))

(defn centroid
  "Area centroid of a ring. Degenerate rings (fewer than three distinct
  corners, or zero area) fall back to the vertex mean instead of dividing by
  zero."
  [pts]
  (let [n (count pts)
        mean (fn [] (vmul (reduce v+ [0.0 0.0] pts) (/ 1.0 (max 1 n))))]
    (if (< n 3)
      (mean)
      (let [[a cx cy]
            (loop [i 0 a 0.0 cx 0.0 cy 0.0]
              (if (>= i n)
                [a cx cy]
                (let [[x0 y0] (nth pts i)
                      [x1 y1] (nth pts (mod (inc i) n))
                      cross (- (* x0 y1) (* x1 y0))]
                  (recur (inc i) (+ a cross)
                         (+ cx (* (+ x0 x1) cross))
                         (+ cy (* (+ y0 y1) cross))))))
            area (* 0.5 a)]
        (if (< (Math/abs area) 1e-12)
          (mean)
          (let [f (/ 1.0 (* 6.0 area))]
            [(* cx f) (* cy f)]))))))

(defn pt-in-poly?
  "Winding-number containment test, as in the dh std/geom routine."
  [[x y] poly]
  (let [n (count poly)
        cwise (fn [x0 y0 x1 y1] (- (* (- x1 x0) (- y y0)) (* (- x x0) (- y1 y0))))]
    (loop [i 0 j (dec n) wn 0]
      (if (>= i n)
        (not (zero? wn))
        (let [[xi yi] (nth poly i)
              [xj yj] (nth poly j)
              wn (cond
                   (<= yj y) (if (and (> yi y) (pos? (cwise xj yj xi yi))) (inc wn) wn)
                   (<= yi y) (if (neg? (cwise xj yj xi yi)) (dec wn) wn)
                   :else wn)]
          (recur (inc i) i wn))))))

(defn dist-to-line
  "Distance from `p` to the infinite line through `a` and `b`."
  [p a b]
  (let [[ax ay] a
        [bx by] b
        [px py] p
        cx (- bx ax)
        cy (- by ay)
        len-sq (+ (* cx cx) (* cy cy))]
    (if (zero? len-sq)
      0.0
      (let [param (/ (+ (* (- px ax) cx) (* (- py ay) cy)) len-sq)
            dx (- px (+ ax (* param cx)))
            dy (- py (+ ay (* param cy)))]
        (Math/sqrt (+ (* dx dx) (* dy dy)))))))

(defn convex-hull
  "Strictly convex counter-clockwise hull (Andrew's monotone chain). Points on
  the rim between corners are dropped, as in the dh routine."
  [points]
  (let [pts (vec (sort (into #{} points)))]
    (if (< (count pts) 3)
      pts
      (let [cross (fn [o a b]
                    (- (* (- (a 0) (o 0)) (- (b 1) (o 1)))
                       (* (- (a 1) (o 1)) (- (b 0) (o 0)))))
            chain (fn [ordered]
                    (reduce (fn [acc p]
                              (loop [acc acc]
                                (if (and (>= (count acc) 2)
                                         (<= (cross (acc (- (count acc) 2))
                                                    (acc (- (count acc) 1)) p) 0))
                                  (recur (pop acc))
                                  (conj acc p))))
                            [] ordered))
            lower (chain pts)
            upper (chain (rseq pts))]
        (vec (concat (pop lower) (pop upper)))))))

;; ---------------------------------------------------------------- lines

(defn- line-params
  "Parameters `[t s]` where `p0 + t (p1 - p0)` meets `q0 + s (q1 - q0)`, or nil
  for (near-)parallel lines."
  [p0 p1 q0 q1]
  (let [[d0x d0y] (v- p1 p0)
        [d1x d1y] (v- q1 q0)
        vc (- (* d0x d1y) (* d0y d1x))
        scale (+ (* d0x d0x) (* d0y d0y) (* d1x d1x) (* d1y d1y))]
    (when (> (Math/abs vc) (* 1e-12 scale))
      (let [[ex ey] (v- q0 p0)]
        [(/ (- (* ex d1y) (* ey d1x)) vc)
         (/ (- (* ex d0y) (* ey d0x)) vc)]))))

(defn segment-intersection
  "Where the segments p0→p1 and q0→q1 cross, or nil. Both segments are
  half-open at their far end ([0, 1)), matching the dh routine so that a point
  where two edges meet is reported exactly once."
  [p0 p1 q0 q1]
  (when-let [[t s] (line-params p0 p1 q0 q1)]
    (when (and (<= 0.0 t) (< t 1.0) (<= 0.0 s) (< s 1.0))
      (vlerp p0 p1 t))))

(defn ray-intersection
  "Where the ray from `o` through `p` meets the segment a→b (half-open at `b`),
  or nil."
  [o p a b]
  (when-let [[t s] (line-params o p a b)]
    (when (and (<= 0.0 t) (<= 0.0 s) (< s 1.0))
      (vlerp o p t))))

(defn ray-polygon
  "First hit of the ray o→p against the edges of `poly`, or nil."
  [o p poly]
  (let [n (count poly)]
    (loop [i 0]
      (if (>= i n)
        nil
        (or (ray-intersection o p (nth poly i) (nth poly (mod (inc i) n)))
            (recur (inc i)))))))

;; ---------------------------------------------------------------- delaunay / voronoi

(defn- circumcenter
  "Centre of the circle through three points, or nil when they are collinear."
  [ax ay bx by cx cy]
  (let [d (* 2.0 (+ (* ax (- by cy)) (* bx (- cy ay)) (* cx (- ay by))))]
    (when (> (Math/abs d) 1e-12)
      (let [a2 (+ (* ax ax) (* ay ay))
            b2 (+ (* bx bx) (* by by))
            c2 (+ (* cx cx) (* cy cy))
            ux (/ (+ (* a2 (- by cy)) (* b2 (- cy ay)) (* c2 (- ay by))) d)
            uy (/ (+ (* a2 (- cx bx)) (* b2 (- ax cx)) (* c2 (- bx ax))) d)]
        (when (and (< ##-Inf ux ##Inf) (< ##-Inf uy ##Inf))
          [ux uy])))))

(defn delaunay
  "Bowyer-Watson triangulation of `points`.

  Returns `[a b c cx cy]` per triangle: vertex indices into `points` followed
  by the circumcentre. Three super-triangle vertices sit behind the real ones
  at indices n, n+1 and n+2, and the triangles that touch them are kept:
  `voronoi` needs their far-away circumcentres."
  [points]
  (let [n (count points)]
    (if (zero? n)
      []
      (let [xs (double-array (+ n 3))
            ys (double-array (+ n 3))
            [x0 x1 y0 y1]
            (loop [i 0 x0 ##Inf x1 ##-Inf y0 ##Inf y1 ##-Inf]
              (if (>= i n)
                [x0 x1 y0 y1]
                (let [[x y] (nth points i)
                      x (double x)
                      y (double y)]
                  (aset xs i x)
                  (aset ys i y)
                  (recur (inc i) (min x0 x) (max x1 x) (min y0 y) (max y1 y)))))
            dmax (max 1.0 (- x1 x0) (- y1 y0))
            xmid (* 0.5 (+ x1 x0))
            ymid (* 0.5 (+ y1 y0))
            _ (do (aset xs n (- xmid (* 20.0 dmax)))
                  (aset ys n (- ymid dmax))
                  (aset xs (inc n) xmid)
                  (aset ys (inc n) (+ ymid (* 20.0 dmax)))
                  (aset xs (+ n 2) (+ xmid (* 20.0 dmax)))
                  (aset ys (+ n 2) (- ymid dmax)))
            cap (max 16 (* 4 n))
            ta (long-array cap) tb (long-array cap) tc (long-array cap)
            tcx (double-array cap) tcy (double-array cap) tr2 (double-array cap)
            tdone (long-array cap)
            ea (long-array (* 3 cap)) eb (long-array (* 3 cap))
            put! (fn [t a b c]
                   (when-let [[ux uy] (circumcenter (aget xs a) (aget ys a)
                                                    (aget xs b) (aget ys b)
                                                    (aget xs c) (aget ys c))]
                     (aset ta t a)
                     (aset tb t b)
                     (aset tc t c)
                     (aset tcx t ux)
                     (aset tcy t uy)
                     (let [dx (- (aget xs b) ux)
                           dy (- (aget ys b) uy)]
                       (aset tr2 t (+ (* dx dx) (* dy dy))))
                     (aset tdone t 0)
                     true))
            copy! (fn [from to]
                    (aset ta to (aget ta from))
                    (aset tb to (aget tb from))
                    (aset tc to (aget tc from))
                    (aset tcx to (aget tcx from))
                    (aset tcy to (aget tcy from))
                    (aset tr2 to (aget tr2 from))
                    (aset tdone to (aget tdone from)))
            insert (fn [ntri p]
                     (let [px (aget xs p)
                           py (aget ys p)
                           [ntri ne]
                           (loop [t 0 ntri ntri ne 0]
                             (if (< t ntri)
                               (if (pos? (aget tdone t))
                                 (recur (inc t) ntri ne)
                                 (let [dx (- px (aget tcx t))
                                       dy (- py (aget tcy t))]
                                   (cond
                                     ;; the circle lies wholly left of a point that is
                                     ;; as far left as any still to come: retire it
                                     (and (< (aget tcx t) px) (> (* dx dx) (aget tr2 t)))
                                     (do (aset tdone t 1) (recur (inc t) ntri ne))

                                     (<= (+ (* dx dx) (* dy dy))
                                         (+ (* 1.000000000001 (aget tr2 t)) 1e-12))
                                     (do (aset ea ne (aget ta t)) (aset eb ne (aget tb t))
                                         (aset ea (inc ne) (aget tb t)) (aset eb (inc ne) (aget tc t))
                                         (aset ea (+ ne 2) (aget tc t)) (aset eb (+ ne 2) (aget ta t))
                                         (let [last (dec ntri)]
                                           (when (< t last) (copy! last t)))
                                         (recur t (dec ntri) (+ ne 3)))

                                     :else (recur (inc t) ntri ne))))
                               [ntri ne]))]
                       (let [mark (long-array ne)  ; shared edges appear twice, once each way
                             _ (loop [i 0]
                                 (when (< i ne)
                                   (loop [j (inc i)]
                                     (when (< j ne)
                                       (when (or (and (= (aget ea i) (aget eb j))
                                                      (= (aget eb i) (aget ea j)))
                                                 (and (= (aget ea i) (aget ea j))
                                                      (= (aget eb i) (aget eb j))))
                                         (aset mark i 1)
                                         (aset mark j 1))
                                       (recur (inc j))))
                                   (recur (inc i))))]
                         (loop [i 0 ntri ntri]
                           (if (>= i ne)
                             ntri
                             (recur (inc i)
                                    (if (and (zero? (aget mark i))
                                             (put! ntri (aget ea i) (aget eb i) p))
                                      (inc ntri)
                                      ntri)))))))
            order (sort-by #(aget xs %) (range n))
            final (reduce insert (if (put! 0 n (inc n) (+ n 2)) 1 0) order)]
        (mapv (fn [t]
                [(aget ta t) (aget tb t) (aget tc t) (aget tcx t) (aget tcy t)])
              (range final))))))

(defn voronoi
  "Voronoi cells of `points`, one ring per site, counter-clockwise around it.

  Interior sites get their ordinary bounded cell; sites on the convex hull get
  a ring that runs out to the super-triangle's circumcentres, far outside the
  point cloud. A site with no incident triangle (a duplicate) gets an empty
  ring."
  [points]
  (let [n (count points)
        acc (reduce (fn [acc [a b c cx cy]]
                      (cond-> acc
                        (< a n) (update a conj [cx cy])
                        (< b n) (update b conj [cx cy])
                        (< c n) (update c conj [cx cy])))
                    (vec (repeat n []))
                    (delaunay points))]
    (mapv (fn [i]
            (let [[sx sy] (nth points i)]
              (vec (sort-by #(Math/atan2 (- (% 1) sy) (- (% 0) sx)) (acc i)))))
          (range n))))

;; ---------------------------------------------------------------- curves

(defn cubic-point
  "Point at `t` on the cubic bezier `[p0 c1 c2 p3]`."
  [[p0 c1 c2 p3] t]
  (let [t (double t)
        u (- 1.0 t)
        u2 (* u u)
        t2 (* t t)]
    (v+ (vmul p0 (* u2 u))
        (vmul c1 (* 3.0 u2 t))
        (vmul c2 (* 3.0 u t2))
        (vmul p3 (* t2 t)))))

(defn quad-point
  "Point at `t` on the quadratic bezier `[p0 c1 p1]`."
  [[p0 c1 p1] t]
  (let [t (double t)
        u (- 1.0 t)]
    (v+ (vmul p0 (* u u)) (vmul c1 (* 2.0 u t)) (vmul p1 (* t t)))))

(defn- collapse-repeats
  "Drop knots that repeat the previous one, so spline arithmetic never divides
  by a zero chord."
  [points]
  (reduce (fn [acc p]
            (if (and (seq acc) (< (vdist (peek acc) p) 1e-9))
              acc
              (conj acc p)))
          [] points))

(defn- straight-segments
  "The degenerate spline through fewer than three knots: one cubic per chord."
  [points]
  (mapv (fn [[a b]]
          (let [d (v- b a)]
            [a (v+ a (vmul d (/ 1.0 3.0))) (v+ a (vmul d (/ 2.0 3.0))) b]))
        (partition 2 1 points)))

(defn- thomas
  "Solve the tridiagonal system with sub-/diagonal-/super-diagonal `a` `b` `c`
  and right-hand side `d` (all double arrays of equal length)."
  [a b c d]
  (let [m (alength b)
        cp (double-array m)
        dp (double-array m)
        x (double-array m)]
    (aset cp 0 (/ (aget c 0) (aget b 0)))
    (aset dp 0 (/ (aget d 0) (aget b 0)))
    (loop [i 1]
      (when (< i m)
        (let [denom (- (aget b i) (* (aget cp (dec i)) (aget a i)))]
          (aset cp i (/ (aget c i) denom))
          (aset dp i (/ (- (aget d i) (* (aget dp (dec i)) (aget a i))) denom))
          (recur (inc i)))))
    (let [n (dec m)]
      (aset x n (aget dp n))
      (loop [i (- n 1)]
        (when (>= i 0)
          (aset x i (- (aget dp i) (* (aget cp i) (aget x (inc i)))))
          (recur (dec i)))))
    x))

(defn hobby-spline
  "Hobby's curvature-continuous spline through `points` as cubic bezier
  segments `[p0 c1 c2 p3]` (the shape METAPOST draws with `..`). `omega` is the
  tension parameter; the original passes 1.0."
  [points omega]
  (let [points (collapse-repeats points)
        n (dec (count points))]
    (cond
      (< n 1) []
      (= n 1) (straight-segments points)
      :else
      (let [chords (mapv (fn [i] (v- (points i) (nth points (dec i)))) (range 1 (inc n)))
            d (double-array (map vmag chords))
            gamma (double-array (inc n))
            _ (doseq [i (range 1 n)]
                (aset gamma i (vangle-between (nth chords (dec i)) (chords i))))
            m (inc n)
            c (/ 2.0 3.0)
            rho (fn [alpha beta]
                  (/ 2.0 (+ 1.0 (* c (Math/cos beta)) (* (- 1.0 c) (Math/cos alpha)))))
            a (double-array m) b (double-array m) cc (double-array m) dd (double-array m)]
        (aset a 0 0.0)
        (aset b 0 (+ 2.0 omega))
        (aset cc 0 (+ (* 2.0 omega) 1.0))
        (aset dd 0 (* -1.0 (aget cc 0) (aget gamma 1)))
        (doseq [i (range 1 n)]
          (let [dm (aget d (dec i))
                di (aget d i)]
            (aset a i (/ 1.0 dm))
            (aset b i (/ (+ (* 2.0 dm) (* 2.0 di)) (* dm di)))
            (aset cc i (/ 1.0 di))
            (aset dd i (/ (* -1.0 (+ (* 2.0 (aget gamma i) di)
                                     (* (aget gamma (inc i)) dm)))
                          (* dm di)))))
        (aset a n (+ (* 2.0 omega) 1.0))
        (aset b n (+ 2.0 omega))
        (aset cc n 0.0)
        (aset dd n 0.0)
        (let [alpha (thomas a b cc dd)
              beta (double-array m)]
          (doseq [i (range n)]
            (aset beta i (- (* -1.0 (aget gamma (inc i))) (aget alpha (inc i)))))
          (aset beta n (* -1.0 (aget alpha n)))
          (mapv (fn [i]
                  (let [p0 (points i)
                        p3 (points (inc i))
                        ra (* (rho (aget alpha i) (aget beta i)) (aget d i) (/ 1.0 3.0))
                        rb (* (rho (aget beta i) (aget alpha i)) (aget d i) (/ 1.0 3.0))]
                    [p0
                     (v+ p0 (vmul (vnorm (vrot (chords i) (aget alpha i))) ra))
                     (v- p3 (vmul (vnorm (vrot (chords i) (- (aget beta i)))) rb))
                     p3]))
                (range n)))))))

(defn- natural-solve
  "The dh tridiagonal solve for natural cubic control points: diagonal 2, then
  4, ending at 3.5."
  [rhs]
  (let [m (alength rhs)
        x (double-array m)
        tmp (double-array m)
        b (volatile! 2.0)]
    (aset x 0 (/ (aget rhs 0) @b))
    (loop [i 1]
      (when (< i m)
        (aset tmp i (/ 1.0 @b))
        (vreset! b (- (if (< i (dec m)) 4.0 3.5) (aget tmp i)))
        (aset x i (/ (- (aget rhs i) (aget x (dec i))) @b))
        (recur (inc i))))
    (loop [i 1]
      (when (< i m)
        (aset x (- m 1 i) (- (aget x (- m 1 i)) (* (aget tmp (- m i)) (aget x (- m i)))))
        (recur (inc i))))
    x))

(defn natural-cubic-spline
  "C2 natural cubic spline through `points` as cubic bezier segments, the
  interpolation the typeface variant of the original used for its vines."
  [points]
  (let [points (collapse-repeats points)
        n (dec (count points))]
    (cond
      (< n 1) []
      (= n 1) (straight-segments points)
      :else
      (let [solve-k (fn [k]
                      (let [m (dec (count k))
                            rhs (double-array m)]
                        (aset rhs 0 (+ (aget k 0) (* 2.0 (aget k 1))))
                        (doseq [i (range 1 (dec m))]
                          (aset rhs i (+ (* 4.0 (aget k i)) (* 2.0 (aget k (inc i))))))
                        (aset rhs (dec m) (/ (+ (* 8.0 (aget k (dec m))) (aget k m)) 2.0))
                        (natural-solve rhs)))
            xs (double-array (map first points))
            ys (double-array (map second points))
            p1x (solve-k xs)
            p1y (solve-k ys)]
        (mapv (fn [i]
                (let [p0 (points i)
                      p3 (points (inc i))
                      c1 [(aget p1x i) (aget p1y i)]
                      c2 (if (< i (- n 1))
                           [(- (* 2.0 (aget xs (inc i))) (aget p1x (inc i)))
                            (- (* 2.0 (aget ys (inc i))) (aget p1y (inc i)))]
                           [(/ (+ (aget xs n) (aget p1x (dec n))) 2.0)
                            (/ (+ (aget ys n) (aget p1y (dec n))) 2.0)])]
                  [p0 c1 c2 p3]))
              (range n))))))

;; ---------------------------------------------------------------- paths
;;
;; A path is the renderer-agnostic shape every ornament is built from:
;;
;;   {:start [x y]
;;    :segs  [[:l p] | [:q c p] | [:c c1 c2 p] ...]
;;    :closed? boolean}
;;
;; Curves stay curves: the original flattened its beziers at t += 0.05 because
;; its rasteriser only took polylines, and Slughorn does not need that.

(defn path
  [start segs closed?]
  {:start start :segs (vec segs) :closed? (boolean closed?)})

(defn polyline-path
  [pts closed?]
  {:start (first pts)
   :segs (mapv (fn [p] [:l p]) (rest pts))
   :closed? (boolean closed?)})

(defn bezier-path
  "A closed contour from cubic `segments` `[p0 c1 c2 p3]`, each starting where
  the previous one ended."
  [segments]
  {:start (first (first segments))
   :segs (mapv (fn [[_ c1 c2 p]] [:c c1 c2 p]) segments)
   :closed? true})

(defn path-points
  "A path flattened to a polyline (curves sampled), for measuring."
  [{:keys [start segs]}]
  (loop [from start segs (seq segs) acc [start]]
    (if-not segs
      acc
      (let [seg (first segs)
            pts (case (first seg)
                  :l [(seg 1)]
                  :q (map (fn [t] (quad-point [from (seg 1) (seg 2)] t))
                          (map #(/ % 8.0) (range 1 9)))
                  :c (map (fn [t] (cubic-point [from (seg 1) (seg 2) (seg 3)] t))
                          (map #(/ % 12.0) (range 1 13))))
            pts (vec pts)]
        (recur (peek pts) (next segs) (into acc pts))))))

(defn path-area
  "Signed area of a path's control polygon. Its sign is the orientation the
  flattened path has, which is all that matters for winding."
  [{:keys [start segs]}]
  (poly-area (cons start (mapcat (fn [seg]
                                   (case (first seg)
                                     :l [(seg 1)]
                                     :q [(seg 1) (seg 2)]
                                     :c [(seg 1) (seg 2) (seg 3)]))
                                 segs))))

(defn reverse-path
  "The same geometry traversed the other way. A closed contour keeps its start
  vertex; when its last segment is the implicit closing line, that line becomes
  the first explicit segment. An open path starts where it used to end."
  [{:keys [start segs closed?]}]
  (let [k (count segs)]
    (if (zero? k)
      {:start start :segs [] :closed? closed?}
      (let [points (into [start] (map peek segs))
            flipped (fn [seg to]
                      (case (first seg)
                        :l [:l to]
                        :q [:q (seg 1) to]
                        :c [:c (seg 2) (seg 1) to]))
            reversed (mapv flipped (rseq segs) (rseq (subvec points 0 k)))]
        (if (and closed? (not= (peek points) start))
          {:start start
           :segs (into [[:l (peek points)]] (pop reversed))
           :closed? true}
          {:start (peek points)
           :segs reversed
           :closed? closed?})))))

(defn ccw
  "`path` with its contours wound counter-clockwise, so that overlapping
  contours add under the non-zero rule instead of cancelling."
  [path]
  (if (neg? (path-area path)) (reverse-path path) path))

(defn ellipse-path
  "A closed counter-clockwise ellipse of radii `rx` `ry`, rotated by `angle`
  and centred on `center`, as four cubic beziers."
  [center rx ry angle]
  (let [k 0.5522847498307936
        at (fn [u v] (v+ center (vrot [(* u rx) (* v ry)] angle)))
        nk (- k)
        n1 -1.0
        ring [[[1.0 0.0] [1.0 k] [k 1.0] [0.0 1.0]]
              [[0.0 1.0] [nk 1.0] [n1 k] [n1 0.0]]
              [[n1 0.0] [n1 nk] [nk n1] [0.0 n1]]
              [[0.0 n1] [k n1] [1.0 nk] [1.0 0.0]]]]
    (bezier-path (map (fn [quad] (mapv #(apply at %) quad)) ring))))
