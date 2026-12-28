(ns flower-patterns.test-runner
  (:require [clojure.test :as t]
            flower-patterns.geom-test
            flower-patterns.pattern-test
            flower-patterns.rng-test
            flower-patterns.scene-test))

(defn -main [& _]
  (let [{:keys [fail error]} (t/run-tests 'flower-patterns.rng-test
                                           'flower-patterns.geom-test
                                           'flower-patterns.pattern-test
                                           'flower-patterns.scene-test)]
    (System/exit (if (zero? (+ fail error)) 0 1))))
