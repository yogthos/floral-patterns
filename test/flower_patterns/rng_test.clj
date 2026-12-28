(ns flower-patterns.rng-test
  (:require [clojure.test :refer [deftest is testing]]
            [flower-patterns.rng :as rng]))

(deftest seeded-generators-are-reproducible
  (let [draw (fn [seed] (let [r (rng/rng seed)]
                          (vec (repeatedly 20 #(rng/next-double r)))))]
    (is (= (draw 42) (draw 42)))
    (is (not= (draw 42) (draw 43)))
    (testing "zero is a usable seed"
      (is (= (draw 0) (draw 0)))
      (is (not= (draw 0) (draw 1))))))

(deftest draws-stay-in-range
  (let [r (rng/rng 7)]
    (is (every? (fn [x] (and (<= 0.0 x) (< x 1.0))) (repeatedly 5000 #(rng/next-double r))))
    (is (every? (fn [x] (and (<= 3.0 x) (< x 9.0))) (repeatedly 5000 #(rng/uniform r 3.0 9.0))))
    (is (every? (fn [x] (and (<= 0 x) (< x 5))) (repeatedly 5000 #(rng/below r 5))))
    (testing "every integer in the range is reachable"
      (is (= 5 (count (distinct (repeatedly 5000 #(rng/below r 5)))))))))

(deftest shuffle-is-a-permutation
  (let [r (rng/rng 1)
        xs (range 50)]
    (is (= (set xs) (set (rng/rand-shuffle r xs))))
    (is (= 50 (count (rng/rand-shuffle r xs))))
    (is (= [] (rng/rand-shuffle r [])))
    (is (= [1] (rng/rand-shuffle r [1])))))
