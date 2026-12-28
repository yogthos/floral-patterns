(ns flower-patterns.scene
  "Turns a pattern into slipstream shapes.

  The original drew every leaf, petal and vein as its own filled-and-stroked
  polygon. Slughorn fills with the non-zero winding rule, so this scene merges
  everything that never overlaps in a way that matters: all leaves into one
  fill plus one outline, all veins into strokes, all vines into two stroke
  passes. Merged shapes are chunked by a segment budget, because a shape's
  band data must fit Slughorn's 65535-texel header limit and a stroked spline
  expands into many curves. That keeps a panel at a few dozen shapes instead
  of a thousand.

  Outlined parts that do overlap on purpose (a flower's petals cover each
  other, and the covering order is visible through the outlines) are layered
  instead: every detail carries its stacking rank, details of equal rank are
  merged into one fill followed by one stroke, and the layers go out in rank
  order. Ornaments never overlap each other, so merging across them keeps
  each one's internal order."
  (:require [flower-patterns.geom :as g]))

(def ^:private outline-width 1.5)
(def ^:private vine-under-width 6.0)
(def ^:private vine-over-width 3.0)

(def curve-budget
  "Path segments per merged shape. A stroke expands each segment into several
  curves and every curve is listed in each band it crosses, so the budget is
  set with strokes in mind; `scene-test` compiles the result through Slughorn
  to keep it honest."
  300)

(defn commands
  "Slipstream path commands for one path."
  [{:keys [start segs closed?]}]
  (vec (concat [[:move-to (first start) (second start)]]
               (map (fn [seg]
                      (case (first seg)
                        :l [:line-to (first (seg 1)) (second (seg 1))]
                        :q [:quad-to (first (seg 1)) (second (seg 1))
                            (first (seg 2)) (second (seg 2))]
                        :c [:bezier-to (first (seg 1)) (second (seg 1))
                            (first (seg 2)) (second (seg 2))
                            (first (seg 3)) (second (seg 3))]))
                    segs)
               (when closed? [[:close]]))))

(defn contours
  "Split a command list back into its subpaths, each starting with :move-to."
  [commands]
  (reduce (fn [acc command]
            (if (= :move-to (first command))
              (conj acc [command])
              (update acc (dec (count acc)) conj command)))
          []
          commands))

(defn merge-contours
  "The commands of several closed paths in one list, each re-wound
  counter-clockwise so overlapping contours add under the non-zero rule
  instead of cancelling."
  [paths]
  (mapcat commands (map g/ccw paths)))

(defn chunk-paths
  "Paths grouped, in order, so that no group holds more than `budget`
  segments. A single path is never split."
  [paths budget]
  (loop [paths (seq paths) chunk [] size 0 chunks []]
    (if-not paths
      (if (seq chunk) (conj chunks chunk) chunks)
      (let [n (count (:segs (first paths)))]
        (if (and (pos? size) (> (+ size n) budget))
          (recur paths [] 0 (conj chunks chunk))
          (recur (next paths) (conj chunk (first paths)) (+ size n) chunks))))))

(defn- layer-of
  "Stacking order of a detail: its rank, with phase-0 details (stamens) just
  before the petal of the same rank."
  [{:keys [rank phase]}]
  (+ (* 4 rank) (* 2 phase)))

(defn layers
  "Details grouped by stacking order, in that order: `[{:z n :paths [...]}]`."
  [details]
  (->> details
       (sort-by layer-of)
       (partition-by layer-of)
       (mapv (fn [group] {:z (layer-of (first group)) :paths (mapv :path group)}))))

(defn- merged
  "One shape per chunk of `paths`, keyed `prefix-index`, each built by
  `(make chunk index)`."
  [prefix paths make]
  (map-indexed (fn [index chunk]
                 (let [[props body] (make chunk)]
                   [:shape (assoc props
                                  :key (keyword (str prefix "-" index))
                                  :path (vec body))]))
               (chunk-paths paths curve-budget)))

(defn shapes
  "One ornament as a flat vector of `[:shape props]` nodes, in the order the
  original renderer drew its layers: background, leaves, veins, the two vine
  passes, flowers, buds. Every shape is keyed, so reconciliation can match it
  across regenerations."
  [{:keys [vines leaves veins flowers buds colors scale width height]}]
  (let [s (double scale)
        outline (:outline colors)
        stroked (fn [w color] (fn [chunk] [{:stroke (* w s) :color color
                                            :join :round :cap :round}
                                           (mapcat commands chunk)]))
        outlined (fn [prefix z color paths]
                   (concat
                     (merged (str prefix "-" z "-fill") paths
                             (fn [chunk] [{:fill color} (merge-contours chunk)]))
                     (merged (str prefix "-" z "-stroke") paths
                             (fn [chunk] [{:stroke (* outline-width s) :color outline
                                          :join :round}
                                         (mapcat commands chunk)]))))]
    (vec (concat
          [[:shape {:key :background :path [[:rect 0 0 width height]]
                    :fill (:background colors)}]]
          (merged "leaves-fill" leaves
                  (fn [chunk] [{:fill (:leaf colors)} (merge-contours chunk)]))
          (merged "leaves-outline" leaves
                  (fn [chunk] [{:stroke (* outline-width s) :color outline :join :round}
                               (mapcat commands chunk)]))
          (merged "veins" veins (stroked outline-width outline))
          (merged "vines-under" vines (stroked vine-under-width outline))
          (merged "vines-over" vines (stroked vine-over-width (:vine colors)))
          (mapcat (fn [{:keys [z paths]}] (outlined "flowers" z (:flower colors) paths))
                  (layers flowers))
          (mapcat (fn [{:keys [z paths]}] (outlined "buds" z (:leaf colors) paths))
                  (layers buds))))))
