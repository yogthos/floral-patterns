(ns flower-patterns.geom-test
  (:require [clojure.test :refer [deftest is testing]]
            [flower-patterns.geom :as g]))

(defn- close?
  "Structural equality with numbers compared up to `tol`."
  [a b tol]
  (cond
    (number? a) (and (number? b) (<= (Math/abs (- (double a) (double b))) tol))
    (coll? a) (and (coll? b)
                   (= (count a) (count b))
                   (every? (fn [[x y]] (close? x y tol)) (map vector a b)))
    :else (= a b)))

(def square [[0 0] [2 0] [2 2] [0 2]])

(defn- finite-point? [[x y]]
  (and (< ##-Inf (double x) ##Inf) (< ##-Inf (double y) ##Inf)))

(deftest vector-arithmetic
  (is (close? [[3.0 5.0]] [(g/v+ [1 2] [2 3])] 0))
  (is (close? [[-1.0 -1.0]] [(g/v- [1 2] [2 3])] 0))
  (is (close? [[2.0 4.0]] [(g/vmul [1 2] 2)] 0))
  (is (= 5.0 (g/vmag [3 4])))
  (is (= [0.6 0.8] (g/vnorm [3 4])))
  (testing "normalising the zero vector stays finite instead of producing NaN"
    (is (= [0.0 0.0] (g/vnorm [0 0]))))
  (is (close? [[-3.0 2.0]] [(g/vperp [2 3])] 0))
  (is (= 5.0 (g/vdist [0 0] [3 4])))
  (is (close? [[1.0 1.0]] [(g/vlerp [0 0] [2 2] 0.5)] 0))
  (is (close? [[0.0 1.0]] [(g/vrot [1 0] (/ Math/PI 2))] 1e-9)))

(deftest turn-angle
  (testing "positive is a left (counter-clockwise) turn in y-up coordinates"
    (is (< 0.01 (g/turn-angle [0 0] [1 0] [2 1]) (/ Math/PI 2)))
    (is (< (- (/ Math/PI 2)) (g/turn-angle [0 0] [1 0] [2 -1]) -0.01))
    (is (< (Math/abs (g/turn-angle [0 0] [1 0] [2 0])) 1e-12))))

(deftest polygon-measures
  (testing "signed area follows the shoelace sign"
    (is (= 4.0 (g/poly-area square)))
    (is (= -4.0 (g/poly-area (rseq square)))))
  (testing "centroid"
    (is (= [1.0 1.0] (g/centroid square)))
    (is (close? [[3.0 1.0]] [(g/centroid [[0 0] [6 0] [3 3]])] 1e-12)))
  (testing "degenerate polygons fall back to the vertex mean instead of NaN"
    (is (= [1.0 1.0] (g/centroid [[0 0] [2 2]])))
    (is (= [0.0 0.0] (g/centroid [])))))

(deftest point-in-polygon
  (let [l-shape [[0 0] [2 0] [2 1] [1 1] [1 2] [0 2]]]
    (is (g/pt-in-poly? [1 1] square))
    (is (g/pt-in-poly? [1 1] (rseq square)) "winding does not matter for a single contour")
    (is (not (g/pt-in-poly? [3 1] square)))
    (is (not (g/pt-in-poly? [-0.5 0.5] square)))
    (is (g/pt-in-poly? [0.5 1.5] l-shape))
    (is (not (g/pt-in-poly? [1.5 1.5] l-shape)))))

(deftest convex-hull
  (testing "interior and collinear points are dropped; the hull is counter-clockwise"
    (is (= square (g/convex-hull [[1 1] [0 0] [2 0] [2 2] [0 2] [1 0] [2 1]])))
    (is (pos? (g/poly-area (g/convex-hull [[5 0] [0 0] [0 5] [2 2] [5 5] [3 1]])))))
  (testing "degenerate inputs"
    (is (= [] (g/convex-hull [])))
    (is (= [[0 0]] (g/convex-hull [[0 0] [0 0]])))
    (is (= [[0 0] [1 1]] (g/convex-hull [[1 1] [0 0]])))))

(deftest segment-intersection
  (is (close? [[1.0 1.0]] [(g/segment-intersection [0 0] [2 2] [0 2] [2 0])] 1e-12))
  (testing "the far end of each segment is half-open, as in the dh std/geom routine"
    (is (nil? (g/segment-intersection [0 0] [1 0] [1 -1] [1 1])) "t = 1 is excluded")
    (is (close? [[1.0 0.0]] [(g/segment-intersection [1 0] [1 2] [0 0] [2 0])] 1e-12) "t = 0 is included")
    (is (close? [[1.0 0.0]] [(g/segment-intersection [0 0] [2 0] [1 0] [1 1])] 1e-12) "s = 0 is included")
    (is (nil? (g/segment-intersection [0 0] [2 0] [1 -1] [1 0])) "s = 1 is excluded"))
  (testing "parallel, collinear and disjoint segments do not intersect"
    (is (nil? (g/segment-intersection [0 0] [1 0] [0 1] [1 1])))
    (is (nil? (g/segment-intersection [0 0] [2 0] [1 0] [3 0])))
    (is (nil? (g/segment-intersection [0 0] [1 0] [3 0] [4 0])))))

(deftest ray-intersection
  (let [box [[1 0] [3 0] [3 2] [1 2]]]
    (is (close? [[3.0 1.0]] [(g/ray-polygon [2 1] [3 1] box)] 1e-12) "from inside, the exit point")
    (is (close? [[3.0 1.0]] [(g/ray-polygon [2 1] [5 1] box)] 1e-12) "the helper point only sets a direction")
    (is (nil? (g/ray-polygon [4 1] [5 1] box)) "the box is behind the ray origin")
    (is (nil? (g/ray-polygon [0 5] [1 5] box)))
    (testing "a ray through a corner still finds the edge that starts there"
      (is (close? [[1.0 2.0]] [(g/ray-polygon [2 2] [1 2] box)] 1e-12)))))

(deftest delaunay-and-voronoi
  (let [pts [[0 0] [10 0] [10 10] [0 10] [5 5]]
        tris (g/delaunay pts)
        real (filter #(every? (set (range 5)) (take 3 %)) tris)
        cells (g/voronoi pts)]
    (testing "the triangulation covers every point"
      (is (= 4 (count real)) "a square plus its centre has four triangles")
      (is (= (set (range 5)) (set (mapcat identity (map #(take 3 %) real))))))
    (testing "cells contain their site; the interior one is bounded and counter-clockwise"
      (is (= 5 (count cells)))
      (is (pos? (g/poly-area (cells 4))))
      (is (every? #(g/pt-in-poly? (pts %) (cells %)) (range 5)))
      (is (< (apply max (map #(g/vdist % [5 5]) (cells 4))) 8.0) "the centre owns the bounded cell")
      (is (> (apply max (map #(g/vdist % [0 0]) (cells 0))) 100.0)
          "a hull site's cell is unbounded in effect"))
    (testing "the cells of neighbouring sites are separated by their bisector"
      (let [[a b] (g/voronoi [[0 0] [10 0]])]
        (is (every? (fn [v] (<= (first v) 5.0)) a) "the left site's cell stays on its side of x = 5")
        (is (every? (fn [v] (>= (first v) 5.0)) b) "the right site's cell stays on its side")
        (is (> (apply max (map #(g/vdist % [0 0]) a)) 100.0) "and reaches far out, unbounded in effect")))
    (testing "degenerate inputs"
      (is (= [] (g/delaunay [])))
      (is (= [] (g/voronoi [])))
      (let [[lone] (g/voronoi [[3 3]])]
        (is (= 3 (count lone)))
        (is (g/pt-in-poly? [3 3] lone)) "a lone point owns a cell that holds it"))))

(deftest bezier-evaluation
  (let [seg [[0 0] [1 1] [2 1] [3 0]]]
    (is (= [0.0 0.0] (g/cubic-point seg 0.0)))
    (is (= [3.0 0.0] (g/cubic-point seg 1.0)))
    (is (close? [[1.5 0.75]] [(g/cubic-point seg 0.5)] 1e-12)))
  (is (close? [[0.5 1.5]] [(g/quad-point [[0 0] [0 2] [2 2]] 0.5)] 1e-12)))

(defn- tangents-continuous? [segs]
  (every? (fn [[a b]]
            (< (Math/abs (g/vcross (g/v- (a 3) (a 2)) (g/v- (b 1) (b 0)))) 1e-6))
          (partition 2 1 segs)))

(deftest hobby-spline
  (let [pts [[0 0] [10 0] [20 5] [30 15]]
        segs (g/hobby-spline pts 1.0)]
    (is (= 3 (count segs)))
    (is (= (butlast pts) (mapv first segs)) "each segment starts on a knot")
    (is (= (rest pts) (mapv #(nth % 3) segs)) "each segment ends on the next knot")
    (is (tangents-continuous? segs) "joins are G1 continuous")
    (testing "every control point is finite"
      (is (every? (fn [s] (every? finite-point? s)) segs))))
  (testing "two knots give one straight segment"
    (let [[seg] (g/hobby-spline [[0 0] [3 0]] 1.0)]
      (is (close? [[0 0] [1 0] [2 0] [3 0]] seg 0))))
  (testing "degenerate input"
    (is (= [] (g/hobby-spline [] 1.0)))
    (is (= [] (g/hobby-spline [[1 1]] 1.0)))
    (is (= 1 (count (g/hobby-spline [[1 1] [1 1] [2 2] [2 2]] 1.0))) "repeated knots are collapsed, not divided by")))

(deftest natural-cubic-spline
  (let [pts [[0 0] [10 0] [20 5] [30 15]]
        segs (g/natural-cubic-spline pts)]
    (is (= 3 (count segs)))
    (is (= (butlast pts) (mapv first segs)))
    (is (= (rest pts) (mapv #(nth % 3) segs)))
    (is (tangents-continuous? segs))
    (testing "a straight run stays straight"
      (let [flat (g/natural-cubic-spline [[0 0] [1 0] [2 0] [3 0]])]
        (is (every? (fn [s] (every? #(zero? (second %)) s)) flat)))))
  (testing "two knots give one straight segment"
    (is (close? [[0 0] [1 1] [2 2] [3 3]] (first (g/natural-cubic-spline [[0 0] [3 3]])) 0)))
  (testing "degenerate input"
    (is (= [] (g/natural-cubic-spline [])))
    (is (= [] (g/natural-cubic-spline [[1 1]])))))

(deftest paths
  (testing "a polyline path round-trips through its points"
    (let [path (g/polyline-path [[0 0] [2 0] [2 2]] false)]
      (is (= [[0 0] [2 0] [2 2]] (g/path-points path)))
      (is (false? (:closed? path)))))
  (testing "curves are flattened for measurement"
    (let [path (g/path [0 0] [[:c [1 1] [2 1] [3 0]]] false)]
      (is (= [0.0 0.0] (mapv double (first (g/path-points path)))))
      (is (= [3.0 0.0] (peek (g/path-points path))))
      (is (< 4 (count (g/path-points path)) 20))))
  (testing "orientation is reported from the control polygon and can be normalised"
    (let [cw (g/polyline-path (rseq square) true)]
      (is (neg? (g/path-area cw)))
      (is (pos? (g/path-area (g/reverse-path cw))))
      (is (= [[0 2] [0 0] [2 0] [2 2]] (g/path-points (g/reverse-path cw)))
          "a closed contour is walked backwards from the same start vertex")
      (is (= [[0 0] [1 1] [2 2]] (g/path-points (g/reverse-path (g/polyline-path [[2 2] [1 1] [0 0]] false))))))
    (let [curved (g/path [0 0] [[:c [1 1] [2 1] [3 0]] [:l [0 0]]] true)]
      (is (= [0 0] (first (g/path-points (g/reverse-path curved)))))
      (is (pos? (g/path-area (g/ccw curved)))))))

(deftest ellipse-path
  (let [e (g/ellipse-path [10 20] 3 2 0.0)
        pts (g/path-points e)]
    (is (:closed? e))
    (is (= 4 (count (:segs e))))
    (is (pos? (g/path-area e)) "counter-clockwise")
    (is (g/pt-in-poly? [10 20] pts))
    (is (every? (fn [[x y]]
                  (close? 1.0
                          (+ (Math/pow (/ (- x 10) 3) 2) (Math/pow (/ (- y 20) 2) 2))
                          1e-2))
                pts)
        "every sampled point lies on the ellipse (the bezier fit is not exact)"))
  (testing "rotation and translation move the whole ellipse"
    (let [rot (g/path-points (g/ellipse-path [5 5] 4 1 (/ Math/PI 2)))]
      (is (close? [[5 9]] [(first rot)] 1e-9))
      (is (every? (fn [[x y]] (and (<= 4 x 6) (<= 1 y 9))) rot)))))
