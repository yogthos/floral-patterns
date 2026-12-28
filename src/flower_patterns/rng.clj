(ns flower-patterns.rng
  "A tiny deterministic generator so a seed fully determines a pattern.

  xorshift32 over a volatile seed: no host RNG and no shims, so the same numbers
  come out on every run and platform. The original used `rand.seed(0x5EED)` for
  the same reason; the stream differs, so patterns are variations on the
  original rather than reproductions of its exact output.")

(defn- step ^long [^long x]
  (let [x (bit-and 0xFFFFFFFF (bit-xor x (bit-shift-left x 13)))
        x (bit-and 0xFFFFFFFF (bit-xor x (unsigned-bit-shift-right x 17)))]
    (bit-and 0xFFFFFFFF (bit-xor x (bit-shift-left x 5)))))

(defn rng
  "A generator for `seed` (any long). The state is warmed up so that nearby
  seeds, and zero (xorshift's fixed point), give unrelated streams."
  [seed]
  (let [s (let [s (bit-and 0xFFFFFFFF (long seed))]
            (if (zero? s) 0x9E3779B9 s))]
    (volatile! (step (step (step s))))))

(defn next-double
  "Uniform in [0, 1)."
  [r]
  (let [x (unsigned-bit-shift-right (vswap! r step) 1)]
    (/ (double x) 2147483648.0)))

(defn uniform
  "Uniform in [lo, hi)."
  [r lo hi]
  (+ (double lo) (* (next-double r) (- (double hi) (double lo)))))

(defn below
  "Uniform integer in [0, n)."
  [r n]
  (min (dec (long n)) (long (* (next-double r) (double n)))))

(defn rand-shuffle
  "Fisher-Yates: a new vector with `xs` in random order."
  [r xs]
  (let [v (object-array (vec xs))]
    (loop [i (dec (alength v))]
      (if (pos? i)
        (let [j (below r (inc i))
              t (aget v i)]
          (aset v i (aget v j))
          (aset v j t)
          (recur (dec i)))
        (vec v)))))
