(ns flower-patterns.main
  "The pattern window.

  Three ornaments sit side by side as in the original's demo, one per preset.
  R, space or a click deals a new seed into all of them. `--capture PATH`
  writes the first settled frame to a PPM and quits, which is how the tests
  and the `capture` task look at the renderer's output. With `--port N` (or
  NREPL=1 for 7888) an nREPL server runs beside the window so the pattern can
  be inspected and the code reloaded while it is open."
  (:require [clojure.edn :as edn]
            [clojure.string :as str]
            [flower-patterns.capture :as capture]
            [flower-patterns.pattern :as pattern]
            [flower-patterns.scene :as scene]
            [glimmer.core :as ui]
            [glimmer.ratom :as r]
            [jolt.nrepl]
            [slipstream.glimmer :as sg]
            [slipstream.glimmer-renderer :as renderer]))

(def ^:private margin 50)
(def ^:private gap 50)

(defonce state
  "Everything the window shows. Patterns are generated once per seed in
  `deal!`, not on every render."
  (r/atom {:seed 1
           :presets [1 2 3]
           :options {}
           :patterns {}}))

(defn deal
  "Patterns for every preset at the state's seed."
  [{:keys [seed presets options] :as st}]
  (assoc st :patterns
         (into {}
               (map (fn [preset]
                      [preset (pattern/generate (assoc options :seed seed :preset preset))]))
               presets)))

(defn deal! [] (swap! state deal) nil)

(defn regenerate!
  "A new seed, dealt into every panel."
  []
  (swap! state (comp deal (fn [st] (update st :seed inc))))
  nil)

(defn set-seed!
  [seed]
  (swap! state (comp deal (fn [st] (assoc st :seed (long seed)))))
  nil)

(defn panel
  "One ornament, placed with its top-left corner at `at`."
  [pattern at]
  (let [shapes (scene/shapes pattern)]
    (into [:group {:at at}] shapes)))

(defn- layout
  "The scene extent `[left right bottom top]` (y-down) around the panels."
  [{:keys [presets options]}]
  (let [{:keys [width height]} options]
    {:total-width (+ (* 2 margin) (* (count presets) width) (* (dec (count presets)) gap))
     :total-height (+ (* 2 margin) height)}))

(defn app
  "The root component: a black backdrop, then one panel per preset in the
  original's colours."
  []
  (let [{:keys [patterns presets options] :as st} @state
        {:keys [width height]} options
        ;; the backdrop covers the whole window, whose extent was fixed when
        ;; the window opened, whatever panels are shown now
        [total-width total-height] (:extent st)]
    (into [:group {}
           [:shape {:key :backdrop
                    :path [[:rect 0 0 total-width total-height]]
                    :fill (:background pattern/shared-colors)}]]
          (map-indexed (fn [i preset]
                         (panel (get patterns preset)
                                [(+ margin (* i (+ width gap))) margin]))
                       presets))))

(defn- after-frame!
  "Called on the UI thread after every render: watch the keys, maybe capture."
  [previous-input frames capture-path]
  (when-let [context (sg/current-context)]
    (let [input (renderer/input-snapshot context)
          pressed? (fn [k] (and (get input k) (not (get @previous-input k))))]
      (when (or (pressed? :r) (pressed? :space) (pressed? :left))
        (regenerate!))
      (reset! previous-input input)
      (swap! frames inc)
      ;; the first frames may precede uploads settling; give it a few
      (when (and capture-path (= @frames 4))
        (capture/write-ppm! capture-path (renderer/capture! context))
        (println "wrote" capture-path)
        (renderer/request-close! context))))
  nil)

(def usage
  "Usage: jolt -m flower-patterns.main [options]
  --seed N          first seed (default 1)
  --presets 1,2,3   presets to show, side by side (default 1,2,3)
  --width N         panel width in units (default 512)
  --height N        panel height in units (default 512)
  --samples N       sites per panel before clipping (default 200)
  --spline KIND     hobby or natural (default hobby)
  --clip PATH       EDN file with the clip shape: a vector of [x y] rings,
                    the outline first, then holes (default: the canvas)
  --capture PATH    write the first settled frame to PATH as PPM and quit
  --auto-quit-ms N  quit after N milliseconds
  --port N          serve an nREPL on port N (NREPL=1 in the env means 7888)
  --window-width N  window width in points, keeping the scene's aspect (default 1280)
")

(defn parse-args
  [args]
  (let [number (fn [s] (Long/parseLong s))
        parsed (loop [args (seq args)
                      opts {:seed 1 :presets [1 2 3] :width 512 :height 512 :samples 200
                            :spline :hobby :clip nil :capture nil :auto-quit-ms nil :port nil
                            :window-width 1280}]
                 (if-not args
                   opts
                   (let [[option value & more] args]
                     (case option
                       "--seed" (recur more (assoc opts :seed (number value)))
                       "--presets" (recur more (assoc opts :presets (mapv parse-long (str/split value #","))))
                       "--width" (recur more (assoc opts :width (number value)))
                       "--height" (recur more (assoc opts :height (number value)))
                       "--samples" (recur more (assoc opts :samples (number value)))
                       "--spline" (recur more (assoc opts :spline (keyword value)))
                       "--clip" (recur more (assoc opts :clip (edn/read-string (slurp value))))
                       "--capture" (recur more (assoc opts :capture value))
                       "--auto-quit-ms" (recur more (assoc opts :auto-quit-ms (number value)))
                       "--port" (recur more (assoc opts :port (number value)))
                       "--window-width" (recur more (assoc opts :window-width (number value)))
                       (throw (ex-info (str "Unknown option: " option "\n" usage)
                                       {:option option}))))))
        env-port (System/getenv "NREPL")]
    (assoc parsed
           :port (or (:port parsed)
                     (when env-port (if (= env-port "1") 7888 (parse-long env-port)))))))

(defn run
  "Open the window with the given options (see `parse-args`) and block until
  it closes."
  [opts]
  (let [{:keys [presets capture auto-quit-ms port]}
        opts
        options (cond-> (select-keys opts [:width :height :samples :spline :clip])
                  (nil? (:clip opts)) (dissoc :clip))
        {:keys [total-width total-height]} (layout {:presets presets :options options})
        ;; the window keeps the scene's aspect (the bounds are fixed, so a
        ;; window of any other shape would stretch it); keep it small enough
        ;; that the display never clamps it. The scene is vector, so any window
        ;; size renders it crisply.
        window-width (min (:window-width opts 1280) total-width)
        window-height (long (Math/round (* window-width (/ (double total-height) total-width))))
        previous-input (atom nil)
        frames (atom 0)
        stop-repl (when port (jolt.nrepl/start port))]
    (when stop-repl
      (println "nREPL on port" (or (:port (meta stop-repl)) port)))
    (swap! state (fn [st] (deal (assoc st :seed (:seed opts) :presets presets :options options
                                      :extent [total-width total-height]))))
    (try
      (ui/run app
              :title "Flower Patterns"
              :width window-width
              :height window-height
              :bounds [0 total-width total-height 0]
              :auto-quit-ms auto-quit-ms
              :after-render #(after-frame! previous-input frames capture))
      (finally
        (when stop-repl (stop-repl))))
    nil))

(defn -main
  [& args]
  (try
    (run (parse-args args))
    (System/exit 0)
    (catch Throwable error
      (binding [*out* *err*]
        (println (ex-message error) (ex-data error)))
      (System/exit 1))))
