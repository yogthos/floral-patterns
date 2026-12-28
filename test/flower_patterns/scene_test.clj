(ns flower-patterns.scene-test
  (:require [clojure.string :as str]
            [clojure.test :refer [deftest is testing]]
            [flower-patterns.geom :as g]
            [flower-patterns.pattern :as p]
            [flower-patterns.scene :as s]
            [slipstream.glimmer-compiler :as compiler]
            [slipstream.glimmer-resources :as resources]))

(defn- finite? [x] (< ##-Inf (double x) ##Inf))

(defn- shapes [pattern]
  (->> (s/shapes pattern)
       (filter #(= :shape (first %)))
       (map second)))

(defn- numbers [tree]
  (->> tree (tree-seq coll? seq) (filter number?)))

(defn- index-of [v x]
  (count (take-while #(not= % x) v)))

(defn- layer
  "The layer part of a key, without its chunk index: `:leaves-fill-2` is
  `:leaves-fill`, `:flowers-4-stroke-0` is `:flowers`."
  [k]
  (let [k (keyword (str/replace (name k) #"-\d+$" ""))]
    (if (re-find #"^(flowers|buds)-" (name k))
      (keyword (first (str/split (name k) #"-")))
      k)))

(defn- layer-key [k]
  (let [[_ z kind] (re-find #"^(?:flowers|buds)-(\d+)-(\w+)-\d+$" (name k))]
    (when z [(Long/parseLong z) kind])))

(deftest chunk-paths
  (let [path (fn [n] (g/polyline-path (mapv (fn [i] [i 0]) (range (inc n))) false))]
    (is (= [] (s/chunk-paths [] 10)))
    (is (= [[(path 3) (path 3)]] (s/chunk-paths [(path 3) (path 3)] 10)))
    (is (= [[(path 3) (path 3)] [(path 3) (path 3)]] (s/chunk-paths (repeat 4 (path 3)) 6)))
    (testing "a single path over budget is kept whole and starts a chunk of its own"
      (is (= [[(path 30)] [(path 2)]] (s/chunk-paths [(path 30) (path 2)] 10))))))

(deftest shapes-are-well-formed
  (doseq [preset [1 2 3]]
    (let [props (shapes (p/generate {:seed 11 :preset preset}))]
      (is (seq props))
      (is (every? :key props) "every shape is keyed so reconciliation can match it")
      (is (= (count props) (count (distinct (map :key props)))) "keys are unique")
      (is (every? #(or (:fill %) (:stroke %)) props) "every shape has paint")
      (is (not-any? #(and (:fill %) (:stroke %)) props) "a shape is either filled or stroked")
      (is (every? (fn [{:keys [path key]}]
                    (and (vector? path)
                         (if (= :background key)
                           (= :rect (first (first path)))
                           (= :move-to (first (first path))))))
                  props) "every path starts by moving (the background is a rect)")
      (is (every? (fn [{:keys [path]}] (every? finite? (numbers path))) props)
          "no path command carries NaN or infinity"))))

(deftest every-shape-fits-slughorn
  (doseq [preset [1 2 3]]
    (let [props (shapes (p/generate {:seed 4 :preset preset :width 1024 :height 1024}))]
      (doseq [{:keys [key] :as props} props
              :when (not= :background key)]
        (let [resource (compiler/compile-shape (dissoc props :key))]
          (is (some? resource) (str "preset " preset " " key " compiles"))
          (resources/release! resource))))))

(deftest drawing-order-follows-the-original-renderer
  (let [keys (vec (map :key (shapes (p/generate {:seed 4 :preset 2}))))
        order [:background :leaves-fill :leaves-outline :veins :vines-under :vines-over
               :flowers :buds]
        ranks (mapv #(index-of order (layer %)) keys)]
    (is (= (sort ranks) ranks) "layers come out in the renderer's order")
    (is (every? some? ranks))
    (doseq [l order]
      (is (some #(= l (layer %)) keys) (str l " is present")))))

(deftest outlined-elements-are-layered-so-overlaps-keep-their-order
  (let [element (fn [rank phase x] {:rank rank :phase phase :kind (if (zero? phase) :stamen :petal)
                                    :path (g/polyline-path [[x 0] [(+ x 1) 0] [(+ x 1) 1]] true)})
        pattern {:vines [] :leaves [] :veins [] :buds [] :scale 1
                 :colors {:background [0 0 0 1] :outline [0 0 0 1] :leaf [0 1 0 1]
                          :vine [0 0 1 1] :flower [1 0 0 1]}
                 :flowers [(element 1 1 0) (element 0 1 5) (element 0 0 9) (element 0 0 12)
                           (element 1 0 3)]}
        props (shapes pattern)]
    (is (= [:background
            :flowers-0-fill-0 :flowers-0-stroke-0
            :flowers-2-fill-0 :flowers-2-stroke-0
            :flowers-4-fill-0 :flowers-4-stroke-0
            :flowers-6-fill-0 :flowers-6-stroke-0]
           (mapv :key props))
        "stamens of rank 0, petal 0, stamens of rank 1, petal 1: each layer is a fill then its outline")
    (testing "elements that share a layer are merged into one contour list"
      (let [stamens (:path (first (filter #(= :flowers-0-fill-0 (:key %)) props)))]
        (is (= 2 (count (s/contours stamens))))))))

(deftest flowers-keep-their-rank-order
  (let [flowers (mapv layer-key
                      (->> (shapes (p/generate {:seed 4 :preset 2}))
                           (map :key)
                           (filter #(str/starts-with? (name %) "flowers-"))))]
    (is (seq flowers))
    (is (every? some? flowers))
    (is (= (sort-by first flowers) flowers) "ranks come out in order")
    (doseq [[z keys] (group-by first flowers)]
      (let [kinds (map second keys)]
        (is (= (sort-by #(if (= % "fill") 0 1) kinds) kinds)
            (str "rank " z " draws all its fills before any of its strokes"))))))

(deftest merged-contours-share-one-orientation
  (let [cw (g/polyline-path [[0 0] [0 2] [2 2] [2 0]] true)
        ccw (g/polyline-path [[0 0] [2 0] [2 2] [0 2]] true)
        leaf {:vines [] :leaves [cw ccw] :veins [] :flowers [] :buds [] :scale 1
              :colors {:background [0 0 0 1] :outline [0 0 0 1] :leaf [0 1 0 1] :vine [0 0 1 1]}}
        fill (:path (first (filter #(= :leaves-fill-0 (:key %)) (shapes leaf))))]
    (is (= 2 (count (s/contours fill))))
    (is (= [0.0 0.0] (mapv double (rest (first fill))))
        "a reversed closed contour still starts at its own first vertex")
    (testing "every contour in the merged shape winds counter-clockwise"
      (is (every? (fn [commands]
                    (->> commands
                         (filter #(#{:move-to :line-to} (first %)))
                         (map rest)
                         g/poly-area
                         pos?))
                  (s/contours fill))))))
