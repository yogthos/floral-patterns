(ns flower-patterns.pattern-test
  (:require [clojure.test :refer [deftest is testing]]
            [flower-patterns.geom :as g]
            [flower-patterns.pattern :as p]))

(defn- finite? [x] (< ##-Inf (double x) ##Inf))

(def presets [1 2 3])

(deftest generate-is-deterministic
  (doseq [preset presets]
    (let [a (p/generate {:seed 7 :preset preset})
          b (p/generate {:seed 7 :preset preset})
          c (p/generate {:seed 8 :preset preset})]
      (is (= a b) (str "preset " preset " is reproducible"))
      (is (not= a c) (str "preset " preset " depends on the seed")))))

(deftest every-coordinate-is-finite
  (doseq [preset presets]
    (let [pattern (p/generate {:seed 3 :preset preset})]
      (is (every? (fn [pt] (every? finite? pt)) (p/all-points pattern))
          (str "preset " preset " leaves no NaN or infinity behind")))))

(deftest the-pattern-has-all-ornament-kinds
  (doseq [preset presets]
    (let [pattern (p/generate {:seed 5 :preset preset})]
      (is (seq (:vines pattern)))
      (is (seq (:leaves pattern)))
      (is (seq (:flowers pattern)))
      (if (= 3 preset)
        (is (empty? (:veins pattern)) "the third preset draws no veins")
        (is (seq (:veins pattern)))))))

(deftest the-plan-gives-every-site-exactly-one-role
  (doseq [preset presets]
    (let [{:keys [plan leaves flowers buds]}
          (p/generate {:seed 5 :preset preset :width 400 :height 400 :samples 120})
          roles (:roles plan)
          n (count roles)
          by-role (frequencies roles)]
      (is (= (count (:sites plan)) n))
      (is (seq roles))
      (is (every? #{:flower :bud :leaf :petal} roles) (str "preset " preset))
      (is (= n (+ (by-role :flower 0) (by-role :bud 0) (by-role :leaf 0) (by-role :petal 0))))
      (is (= (by-role :leaf 0) (count leaves)))
      (testing "the number of sites is what was asked for, give or take dropped degenerate cells"
        (is (> n (* 0.9 120))))
      (testing "vines only run between real corners"
        (is (every? (fn [path] (every? (fn [q] (or (< q -1) (<= 0 q (dec (count (:corners plan)))))) path))
                    (:paths plan)))))))

(deftest the-canvas-bounds-everything
  (let [{:keys [plan]} (p/generate {:seed 9 :width 800 :height 300 :samples 150})
        [width height] [800 300]
        sites (:sites plan)]
    (is (every? (fn [[x y]] (and (<= 0 x width) (<= 0 y height))) sites))
    (testing "sites follow a non-square canvas"
      (is (some (fn [[x y]] (> x 500)) sites))
      (is (not-any? (fn [[_ y]] (> y 300)) sites)))))

(deftest clip-shapes-restrict-the-pattern
  (let [ring [[[100 100] [400 100] [400 400] [100 400]]
              [[200 200] [300 200] [300 300] [200 300]]]
        {:keys [plan]} (p/generate {:seed 1 :clip ring :samples 80})
        sites (:sites plan)
        outside-ring? (fn [[x y]]
                        (or (< x (- 100 1e-6)) (> x (+ 400 1e-6))
                            (< y (- 100 1e-6)) (> y (+ 400 1e-6))
                            (and (< 201 x 299) (< 201 y 299))))]
    (is (seq sites))
    (is (not-any? outside-ring? sites) "no site lands outside the ring or in its hole")
    (is (not-any? outside-ring? (apply concat (:cells plan))) "no cell vertex does either")
    (testing "a clip shape with a hole keeps sites on both sides of it"
      (is (some (fn [[x y]] (< x 200)) sites))
      (is (some (fn [[x y]] (> x 300)) sites)))))

(deftest leaf-width-floors-at-a-fifteenth-of-its-length
  (let [frame #'flower-patterns.pattern/leaf-frame
        near? (fn [a b] (< (g/vdist a b) 1e-9))]
    (testing "a stubby segment is widened to 15% of the way to the far vertex, times 1.3"
      (let [{:keys [d q0]} (frame [9 0] [11 0] [10 40] [10 120])]
        (is (near? [10 0] q0))
        (is (near? [(* 120 0.15 1.3) 0] d))))
    (testing "a long segment keeps its own half length, times 1.3"
      (let [{:keys [d]} (frame [0 0] [40 0] [20 40] [20 60])]
        (is (near? [(* 20 1.3) 0] d))))))

(deftest bad-options-fail-loudly
  (is (thrown-with-msg? Throwable #"preset" (p/generate {:preset 4})))
  (is (thrown-with-msg? Throwable #"clip shape" (p/generate {:clip []})))
  (is (thrown-with-msg? Throwable #"clip shape" (p/generate {:clip [[[0 0] [1 1]]]})))
  (is (thrown-with-msg? Throwable #"positive" (p/generate {:samples 0})))
  (is (thrown-with-msg? Throwable #"spline" (p/generate {:spline :catmull-rom}))))

