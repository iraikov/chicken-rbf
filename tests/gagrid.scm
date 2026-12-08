;; Two-dimensional Gaussian interpolant on a regular grid.  Loaded by
;; run.scm, which provides test-near and the enclosing test-begin.

(import scheme (chicken base) (chicken format) srfi-1 srfi-4 test rbf)

;; Returns the points of the grid X by Y as a flat list
;; (x1 y1 x2 y2 ...), in point-major order.
(define (meshgrid x y)
  (let ((lenx (length x))
        (leny (length y)))
    (let recur ((i 0) (j 0) (xlst x) (ylst y) (ax '()))
      (if (< i lenx)
          (if (< j leny)
              (recur i (+ 1 j)
                     xlst (cdr ylst)
                     (append (reverse (list (car xlst) (car ylst))) ax))
              (recur (+ 1 i) 0 (cdr xlst) y ax))
          (reverse ax)))
    ))

(test-group "ga 2-D grid"
  (let* ((spacing 40.) (peak 20.)
         (xdim 100.) (ydim 100.) (xs spacing) (ys spacing)
         (nxsteps (inexact->exact (+ 1 (round (/ (* 2 xdim) xs)))))
         (nysteps (inexact->exact (+ 1 (round (/ (* 2 ydim) ys)))))
         (xpoints (list-tabulate nxsteps (lambda (x) (- (* x xs) xdim))))
         (ypoints (list-tabulate nysteps (lambda (y) (- (* y ys) ydim))))
         (coords (meshgrid xpoints ypoints))
         (rpoints (list-tabulate (/ (length coords) 2) (lambda (i) peak)))
         (ip (make-interpolant 'ga 2 (/ spacing 2.71828)
                               (list->f64vector coords)
                               (list->f64vector rpoints))))

    ;; The interpolant reproduces the peak value at every grid node.
    (let ((y (eval-interpolant ip (list->f64vector coords))))
      (test "one value per grid node" (length rpoints) (f64vector-length y))
      (test-assert "grid nodes reproduce the peak value"
                   (every (lambda (k) (< (abs (- peak (f64vector-ref y k))) 1e-6))
                          (iota (f64vector-length y)))))

    ;; Evaluation on a fine grid returns one finite value per point.
    (let* ((dx 1.0) (dy 1.0)
           (ixsteps (inexact->exact (+ 1 (round (/ (* 2 xdim) dx)))))
           (iysteps (inexact->exact (+ 1 (round (/ (* 2 ydim) dy)))))
           (ixpoints (list-tabulate ixsteps (lambda (x) (- (* x dx) xdim))))
           (iypoints (list-tabulate iysteps (lambda (y) (- (* y dy) ydim))))
           (icoords (meshgrid ixpoints iypoints))
           (y (eval-interpolant ip (list->f64vector icoords)))
           (n (/ (length icoords) 2)))
      (test "one value per fine-grid point" n (f64vector-length y))
      (test-assert "fine-grid values are finite"
                   (every (lambda (k) (finite? (f64vector-ref y k)))
                          (iota n))))))
