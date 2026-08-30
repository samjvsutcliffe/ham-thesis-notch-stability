(in-package :cl-mpm/examples/ice/cliff-stability)
(defun plot (sim)
  ;No plotting
  (format t "~A ~%" (local-time:now))
  )
(defun plot-domain ()
  ;No plotting
  (format t "~A ~%" (local-time:now))
  )

(defmethod cl-mpm/damage::damage-model-calculate-y ((mp cl-mpm/particle::particle-ice-brittle) dt)
  (with-accessors ((undamaged-stress cl-mpm/particle::mp-undamaged-stress)
                   (y cl-mpm/particle::mp-damage-y-local)
                   (strain cl-mpm/particle::mp-strain)
                   (trial-strain cl-mpm/particle::mp-trial-strain)
                   (plastic-strain cl-mpm/particle::mp-strain-plastic)
                   (ps-vm cl-mpm/particle::mp-strain-plastic-vm)
                   (damage cl-mpm/particle:mp-damage)
                   (pressure cl-mpm/particle::mp-pressure)
                   (init-stress cl-mpm/particle::mp-initiation-stress)
                   (ybar cl-mpm/particle::mp-damage-ybar)
                   (angle cl-mpm/particle::mp-friction-angle)
                   (de cl-mpm/particle::mp-elastic-matrix)
                   (def cl-mpm/particle::mp-deformation-gradient)
                   (E cl-mpm/particle::mp-e)
                   (nu cl-mpm/particle::mp-nu)
                   (j cl-mpm/particle::mp-deformation-jacobian-strain)
                   (pd-inc cl-mpm/particle::mp-plastic-damage-evolution))
      mp
    (declare (double-float E ps-vm angle pressure))
    (progn
      (let* ((ps-y (sqrt (* E (expt ps-vm 2))))
             ;(stress (cl-mpm/constitutive:linear-elastic-mat strain de))
             (stress-pressure
               (cl-mpm/fastmaths:fast-.+
                undamaged-stress
                (cl-mpm/utils:voigt-eye (*
                                         *alpha*
                                         j
                                         (- pressure)
                                         )))))
        (setf y
              (*
               (+
                (if pd-inc ps-y 0d0)
                ;(cl-mpm/damage::tensile-energy-norm strain e de)
                ;; (cl-mpm/damage::criterion-mohr-coloumb-rankine-stress-tensile stress-pressure angle)
                (cl-mpm/damage::criterion-mohr-coloumb-stress-tensile stress-pressure angle)
                ;(cl-mpm/damage::criterion-mohr-coloumb-rankine-stress-tensile stress-pressure angle)
                )))))))

(let ((threads (parse-integer (if (uiop:getenv "OMP_NUM_THREADS") (uiop:getenv "OMP_NUM_THREADS") "16"))))
  (cl-mpm/utils::set-workers threads)
  ;(setf lparallel:*kernel* (lparallel:make-kernel threads :name "custom-kernel"))
  (format t "Thread count ~D~%" threads))

(defparameter *ref* (parse-float:parse-float (if (uiop:getenv "REFINE") (uiop:getenv "REFINE") "1")))
(defparameter *height* (parse-float:parse-float (if (uiop:getenv "HEIGHT") (uiop:getenv "HEIGHT") "400")))
(defparameter *cliff-height* (parse-float:parse-float (if (uiop:getenv "CLIFF_HEIGHT") (uiop:getenv "CLIFF_HEIGHT") "100")))
(defparameter *floatation* (parse-float:parse-float (if (uiop:getenv "FLOATATION") (uiop:getenv "FLOATATION") "0.9")))
(defparameter *notch-ratio* (parse-float:parse-float (if (uiop:getenv "NOTCH_RATIO") (uiop:getenv "NOTCH_RATIO") "1")))
(defparameter *alpha* (let ((env (uiop:getenv "ALPHA"))) (if env (parse-float:parse-float env) 0d0)))

(format t "Running~%")

;; (defparameter *top-dir* (merge-pathnames "/nobackup/rmvn14/thesis/notch-stability-alpha/"))
(defparameter *top-dir* (merge-pathnames "./data/"))


(defmethod cl-mpm/dynamic-relaxation::convergence-check ((sim cl-mpm/dynamic-relaxation::mpm-sim-dr-ul))
  (if (> (cl-mpm/dynamic-relaxation::sim-dt-loadstep sim) 0d0)
      (progn
        (let ((v (cl-mpm/dynamic-relaxation::max-velocity-criteria sim (cl-mpm/dynamic-relaxation::sim-dt-loadstep sim))))
          (format t "Max velocity ~E~%" v)
          (when (> v 1d0)
            (format t "Maximum velocity error~%")
            (error (make-instance 'early-exit-condition
                                  :stable nil))))
        (let ((d (cl-mpm::reduce-over-global-mps-max
                  sim
                  (lambda (mp)
                    (cl-mpm/fastmaths:mag
                      (cl-mpm/particle::mp-displacement mp))))))
          (format t  "Max disp: ~E~%" d)
          (when (> d 2d0)
            (format t  "Maximum global displacement reached ~E~%" d)
            (error (make-instance 'early-exit-condition
                                  :stable nil))))
        (let ((y (cl-mpm::reduce-over-global-mps-max
                  sim
                  #'cl-mpm/particle::mp-damage-ybar)))
          (when (> y 0d0)
            (when (< y *tensile-strength*)
              (defparameter *early-exit-flag* t)
              (format t  "Maximum global value of y-bar is ~E - yield strength is ~E~%" y *tensile-strength*)
              (error (make-instance 'early-exit-condition
                                    :stable t)))))
        t)
      t))
(defmethod cl-mpm/dynamic-relaxation::damage-increment-criteria ((sim cl-mpm/dynamic-relaxation::mpm-sim-dr-ul))
  (cl-mpm/dynamic-relaxation::damage-increment-criteria-mp sim)
  ;(cl-mpm/dynamic-relaxation::compute-max-damage-energy-crit sim)
  ;(cl-mpm/dynamic-relaxation::compute-max-damage-energy-crit-mp sim)
  )

(defparameter *angle* 38d0)
(defparameter *angle-r* 20d0)
(defparameter *angle-psi* 0d0)
(defparameter *delay-time* 1d4)
(defparameter *delay-exponent* 4d0)
(defparameter *enable-plastic-damage* nil)
(defparameter *gf* 10000d0)
(defparameter *ductility* 10d0)
;(defparameter *tensile-strength* 0.1185d6)
;; (defparameter *tensile-strength* 1d6)
(defparameter *tensile-strength* 0.3d6)
(defparameter *pd-oversize* 1d-3)

(defparameter *length-scaler* 1.5d0)
;(defparameter *length-scale* 10d0)
(defparameter *length-scale* nil)

(defparameter *penalty-epsilon-scale* 1d-2)

(defun save-stabilty-data (output-dir sim stable height floatation notch)
  (let ((filename (merge-pathnames (format nil "data_~A_~A_~A_~A.json" height floatation notch *alpha*) output-dir)))
    (str:to-file
     filename
     (jonathan:to-json
      (list
       :stable stable
       :height height
       :time (cl-mpm::sim-time sim)
       :floatation floatation
       :notch notch
       :alpha *alpha*
       )))))

(let ((stability-dir (merge-pathnames (format nil "./data-cliff-stability/"))))
  (ensure-directories-exist stability-dir)
  (let* ((density 918d0)
         (water-density 1028d0)
         (height *height*)
         (flotation *floatation*))
    (let ((res t))
      (let* ((mps 3)
             (output-dir (merge-pathnames  (format nil "./output-~f-~f-~f-~f/" height flotation *notch-ratio* *alpha*) *top-dir*)))
        (format t "Outputting to ~A~%" output-dir)
        (format t "Problem ~f ~f~%" height flotation)
        (setup :refine *ref*
               :multigrid-refines 0
               :friction 0d0
               :bench-length (float (* height *notch-ratio*) 0d0)
               :ice-height height
               :mps mps
               :hydro-static nil
               :cryo-static nil
               :elasto-static t
               :aspect 8d0
               :slope 0.00d0
               :floatation-ratio flotation
               :use-penalty t)
            (push (list :SCALAR "water-pressure" #'cl-mpm/particle::mp-pressure) (cl-mpm::sim-output-list *sim*))

        (setf (cl-mpm:sim-settings *sim*)
            (list :OCEAN-HEIGHT *water-height*
                  :OFFSET *offset*
                  :ALPHA *alpha*))
        (setf (cl-mpm/buoyancy::bc-viscous-damping *water-bc*) 0d0)
        (setf (cl-mpm/damage::sim-enable-length-localisation *sim*) t)
        (setf (cl-mpm/aggregate::sim-enable-aggregate *sim*) t
              (cl-mpm::sim-ghost-factor *sim*) nil
              (cl-mpm::sim-enable-fbar *sim*) t)
        (cl-mpm/setup::set-mass-filter *sim* 918d0 :proportion 1d-15)
        (let* ((dt-0 1d1)
               (dt-start 1d3)
               (max-time 1d8)
               (adaptive-constant 2)
               (max-adaptive (round (log (/ dt-start dt-0) adaptive-constant))))
          (let ((res nil) )
            (handler-case
                (setf res (cl-mpm/dynamic-relaxation::run-quasi-time
                           *sim*
                           :output-dir output-dir
                           :dt (* dt-0 (expt adaptive-constant max-adaptive))
                           :total-time max-time
                           :dt-scale 0.9d0
                           :conv-criteria 1d-3
                           :substeps (max 5 (* 1 (round (/ height (cl-mpm/mesh::mesh-resolution (cl-mpm:sim-mesh *sim*))) 1)))
                           :sub-conv-steps 40
                           :enable-damage t
                           :enable-plastic t
                           :min-adaptive-steps -20
                           :max-adaptive-steps max-adaptive
                           :adaption-constant adaptive-constant
                           :max-damage-inc 0.9d0
                           :max-plastic-inc nil
                           :max-deformation-gradient 4d0
                           :save-vtk-conv t
                           :save-vtk-dr t
                           :save-vtk-loadstep t
                           :elastic-solver 'cl-mpm/dynamic-relaxation::mpm-sim-quasi-static
                           :plotter (lambda (sim))
                           :post-conv-step
                           (lambda (sim)
                             (cl-mpm:iterate-over-mps
                              (cl-mpm:sim-mps *sim*)
                              (lambda (mp)
                                (cl-mpm/fastmaths:fast-zero (cl-mpm/particle::mp-displacement mp))))) ))
              (early-exit-condition (c)
                (setf res (stable c))
                (setf (cl-mpm:sim-time *sim*) max-time)
                (format t "Early exit~%")))
            (format t "Stability:~E ~E ~A   ~%" height flotation res)
            (save-stabilty-data stability-dir *sim* res height flotation *notch-ratio*)
            (save-stabilty-data output-dir *sim* res height flotation *notch-ratio*)  
            (cl-mpm/dynamic-relaxation::save-vtks *sim* output-dir 0)))))))
