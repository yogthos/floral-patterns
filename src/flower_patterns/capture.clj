(ns flower-patterns.capture
  "Writing a captured frame to disk, for looking at the renderer's output
  without a screen. PPM is trivial to write; ImageMagick or sips turn it into
  a PNG."
  (:import [java.io File FileOutputStream]))

(defn write-ppm!
  "Write an RGBA frame as binary PPM. `pixels` is a byte array as
  `slipstream.glimmer-renderer/capture!` returns it: RGBA, bottom row first."
  [path {:keys [width height pixels]}]
  (let [rgb (byte-array (* width height 3))]
    (dotimes [y height]
      (dotimes [x width]
        (let [source (* 4 (+ (* (- height 1 y) width) x))
              target (* 3 (+ (* y width) x))]
          (aset rgb target (aget pixels source))
          (aset rgb (inc target) (aget pixels (inc source)))
          (aset rgb (+ target 2) (aget pixels (+ source 2))))))
    (.mkdirs (.getParentFile (File. (str path))))
    (with-open [out (FileOutputStream. (File. (str path)))]
      (.write out (.getBytes (str "P6\n" width " " height "\n255\n") "UTF-8"))
      (.write out rgb)))
  path)
