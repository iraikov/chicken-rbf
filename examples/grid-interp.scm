;; Grid interpolation example for the rbf egg.
;;
;; Samples a known function of two variables on a coarse grid, builds
;; a radial basis function interpolant from those samples, and
;; evaluates both the interpolant and the true function on a fine
;; grid.  The result is written as CSV with the tabular egg, one row
;; per fine-grid point:
;;
;;   x, y      coordinates of the point
;;   f_true    value of the true function
;;   f_interp  value of the interpolant
;;   error     f_interp - f_true
;;   node      1 when the point is a training (coarse-grid) point, else 0
;;
;; Usage:
;;
;;   csi -s grid-interp.scm [BASIS [OUTPUT [RINGS]]]
;;
;; BASIS is one of mq, imq, tp, ga (default ga).  OUTPUT is a file
;; name, or - for standard output (the default).  RINGS is the number
;; of extra rings of training points placed outside the domain
;; (default 0).  For speed, compile first with csc grid-interp.scm and
;; run ./grid-interp.
;;
;; Outside rings.  An RBF interpolant is least accurate near the edge
;; of its data, where all the data lies on one side.  When the function
;; can be evaluated outside the domain, sampling it there moves that
;; edge away from the region of interest.  With RINGS = 2 the training
;; grid covers [-140, 140] in both coordinates (15 x 15 points), while
;; the evaluation grid stays on [-100, 100].  This reduces the maximum
;; error on the domain by a factor of about 5 to 7 for every basis.
;; The node column marks only the training points inside the domain.
;;
;; plot-grid-interp.py in this directory plots one or more of these
;; files.  The core of it, with pandas and matplotlib:
;;
;;   import pandas as pd, matplotlib.pyplot as plt
;;   df = pd.read_csv("grid-ga.csv")
;;   fig, axs = plt.subplots(1, 3, figsize=(15, 4))
;;   for ax, col in zip(axs, ["f_true", "f_interp", "error"]):
;;       grid = df.pivot(index="y", columns="x", values=col)
;;       im = ax.pcolormesh(grid.columns, grid.index, grid.values,
;;                          shading="auto")
;;       ax.set_title(col)
;;       fig.colorbar(im, ax=ax)
;;   nodes = df[df.node == 1]
;;   axs[1].scatter(nodes.x, nodes.y, s=4, c="k")
;;   plt.show()

(import scheme (chicken base) (chicken string) (chicken process-context)
        srfi-1 srfi-4 tabular rbf)

;; The function to approximate: a broad Gaussian bump with a ripple.
(define (true-function x y)
  (+ (* 20. (exp (- (/ (+ (* x x) (* y y)) (* 2. 60. 60.)))))
     (* 5. (sin (/ x 30.)) (cos (/ y 30.)))))

;; Domain [-extent, extent] in both coordinates.
(define extent 100.)

;; Spacing of the training grid and of the evaluation grid.  The
;; training spacing is a multiple of the evaluation spacing, so every
;; training point is also an evaluation point.
(define train-spacing 20.)
(define eval-spacing 5.)

;; The coordinates -e, -e + h, ..., e.
(define (axis h e)
  (let ((n (inexact->exact (+ 1 (round (/ (* 2. e) h))))))
    (list-tabulate n (lambda (i) (- (* i h) e)))))

;; The points of the grid XS by YS as a flat f64vector
;; (x1 y1 x2 y2 ...), the point-major layout that rbf expects.
(define (grid-points xs ys)
  (list->f64vector
   (append-map (lambda (x) (append-map (lambda (y) (list x y)) ys)) xs)))

;; The true function at each point of a flat point vector.
(define (sample points)
  (let* ((n (quotient (f64vector-length points) 2))
         (v (make-f64vector n)))
    (do ((k 0 (+ k 1))) ((= k n) v)
      (f64vector-set! v k (true-function (f64vector-ref points (* 2 k))
                                         (f64vector-ref points (+ 1 (* 2 k))))))))

;; True when coordinate C lies on the training grid.  The outside
;; rings extend the grid by whole steps, so this holds with or
;; without them.
(define (on-training-axis? c)
  (let ((q (/ (+ c extent) train-spacing)))
    (< (abs (- q (round q))) 1e-9)))

(define (main basis output rings)
  (let* ((train-axis (axis train-spacing (+ extent (* rings train-spacing))))
         (xd (grid-points train-axis train-axis))
         (fd (sample xd))
         (ip (make-interpolant basis 2 train-spacing xd fd))
         (eval-axis (axis eval-spacing extent))
         (xi (grid-points eval-axis eval-axis))
         (f-true (sample xi))
         (f-interp (eval-interpolant ip xi))
         (port (if output (open-output-file output) (current-output-port)))
         (write-records (writer port)))
    (write-records (list "x" "y" "f_true" "f_interp" "error" "node"))
    (do ((k 0 (+ k 1))) ((= k (f64vector-length f-true)))
      (let ((x (f64vector-ref xi (* 2 k)))
            (y (f64vector-ref xi (+ 1 (* 2 k))))
            (ft (f64vector-ref f-true k))
            (fi (f64vector-ref f-interp k)))
        (write-records
         (map ->string
              (list x y ft fi (- fi ft)
                    (if (and (on-training-axis? x) (on-training-axis? y)) 1 0))))))
    (if output (close-output-port port))))

(define (command-line-argument args k default)
  (if (> (length args) k) (list-ref args k) default))

(let* ((args (command-line-arguments))
       (basis (string->symbol (command-line-argument args 0 "ga")))
       (output (command-line-argument args 1 "-"))
       (rings (string->number (command-line-argument args 2 "0"))))
  (if (not (and (integer? rings) (exact? rings) (>= rings 0)))
      (error 'grid-interp "RINGS must be a non-negative integer" rings))
  (main basis (if (equal? output "-") #f output) rings))
