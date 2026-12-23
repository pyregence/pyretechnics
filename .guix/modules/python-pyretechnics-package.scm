(define-module (python-pyretechnics-package)
  #:use-module ((gnu packages base)            #:select (coreutils))
  #:use-module ((gnu packages check)           #:select (python-pytest))
  #:use-module ((gnu packages emacs)           #:select (emacs-no-x))
  #:use-module ((gnu packages emacs-build)     #:select (emacs-dash
                                                         emacs-s
                                                         emacs-f
                                                         emacs-compat))
  #:use-module ((gnu packages emacs-xyz)       #:select (emacs-htmlize
                                                         emacs-queue
                                                         emacs-string-inflection
                                                         emacs-org
                                                         emacs-parsebib))
  #:use-module ((gnu packages nss)             #:select (nss-certs))
  #:use-module ((gnu packages python)          #:select (python-wrapper))
  #:use-module ((gnu packages python-build)    #:select (python-setuptools
                                                         python-wheel
                                                         python-pypa-build
                                                         python-pyparsing))
  #:use-module ((gnu packages python-science)  #:select (python-dask
                                                         python-distributed
                                                         python-scipy))
  #:use-module ((gnu packages python-web)      #:select (python-tornado))
  #:use-module ((gnu packages python-xyz)      #:select (python-numpy
                                                         python-rasterio
                                                         python-matplotlib
                                                         python-sortedcontainers
                                                         python-cython
                                                         python-twine
                                                         python-pkginfo
                                                         python-fsspec))
  #:use-module ((gnu packages tls)             #:select (openssl))
  #:use-module ((gnu packages version-control) #:select (git))
  #:use-module ((guix build-system emacs)      #:select (emacs-build-system))
  #:use-module ((guix build-system pyproject)  #:select (pyproject-build-system
                                                         pypi-uri))
  #:use-module ((guix download)                #:select (url-fetch))
  #:use-module ((guix gexp)                    #:select (local-file))
  #:use-module ((guix git-download)            #:select (git-predicate
                                                         git-fetch
                                                         git-reference
                                                         git-file-name))
  #:use-module ((guix licenses)                #:select (epl2.0 bsd-3 gpl3))
  #:use-module ((guix packages)                #:select (package
                                                         origin
                                                         base32
                                                         package-propagated-inputs
                                                         package-native-inputs))
  #:use-module ((guix utils)                   #:select (current-source-directory))
  #:use-module ((srfi srfi-1)                  #:select (alist-delete)))

;;============================================================
;; Utility Functions
;;============================================================

(define vcs-file?
  ;; Return true if the given file is under version control.
  (or (git-predicate (dirname (dirname (current-source-directory))))
      (const #t)))

;;============================================================
;; Dependency Packages
;;============================================================

(define-public python-snakeviz
  (package
   (name "python-snakeviz")
   (version "2.2.2")
   (source (origin
            (method url-fetch)
            (uri (pypi-uri "snakeviz" version))
            (sha256 (base32 "10vx7b0rn3gams2qk0dj5xkbiavh8x13hykm2kzk581lirpqq0h8"))))
   (build-system pyproject-build-system)
   (arguments `(#:tests? #f))
   (propagated-inputs (list python-tornado))
   (native-inputs (list python-setuptools python-wheel))
   (home-page "https://jiffyclub.github.io/snakeviz/")
   (synopsis "A web-based viewer for Python profiler output")
   (description "This package provides a web-based viewer for Python profiler output.")
   (license bsd-3)))

;; Cython 3.2 rejects the signatures shared by Pyretechnics' .py and .pxd files.
(define python-cython-3.0
  (package
   (inherit python-cython)
   (version "3.0.12")
   (source (origin
            (method url-fetch)
            (uri (pypi-uri "cython" version))
            (sha256 (base32 "1g71mv8ywixvs0yn59kzqzvi0421jmxh2zf950g6fv77ghlvp25r"))))
   (arguments '(#:tests? #f))))

(define-public python-rasterio-next
  (package
   (inherit python-rasterio)
   (version "1.4.3")
   (source (origin
            (method url-fetch)
            (uri (pypi-uri "rasterio" version))
            (sha256 (base32 "02immzrf8g3ms75nrld4n1jp42www3s1r2n7nan9swy4qzdha7r0"))))
   (propagated-inputs (cons python-pyparsing
                            (map cadr
                                 (alist-delete "python-snuggs"
                                               (alist-delete "python-setuptools"
                                                             (package-propagated-inputs python-rasterio))))))
   (native-inputs (cons* python-fsspec
                         python-numpy
                         python-setuptools
                         (map cadr (package-native-inputs python-rasterio))))))

(define-public emacs-citeproc
  (package
   (name "emacs-citeproc")
   (version "20261110.914")
   (source
    (origin
     (method git-fetch)
     (uri (git-reference
           (url "https://github.com/andras-simonyi/citeproc-el")
           (commit "fdcc71160492dbdd2395325bc37f9aa943b82e43")))
     (file-name (git-file-name name version))
     (sha256
      (base32 "14ak77wip6bp051s95sm1q38bda82ri3bmyvcyqp9h9w72cxwlv1"))))
   (build-system emacs-build-system)
   (arguments '(#:tests? #f)) ; Upstream tests require extra data.
   (propagated-inputs (list emacs-dash
                            emacs-s
                            emacs-f
                            emacs-queue
                            emacs-string-inflection
                            emacs-org
                            emacs-parsebib
                            emacs-compat))
   (home-page "https://github.com/andras-simonyi/citeproc-el")
   (synopsis "A CSL 1.0.2 Citation Processor")
   (description
    "citeproc-el is a library for rendering citations and bibliographies in styles
described in the Citation Style Language (CSL).")
   (license gpl3)))

;;============================================================
;; The Pyretechnics Package
;;============================================================

(define-public python-pyretechnics
  (package
   (name "python-pyretechnics")
   (version "2026.12.23")
   (source (local-file "../.."
                       "pyretechnics-checkout"
                       #:recursive? #t
                       #:select?    vcs-file?))
   (build-system pyproject-build-system) ; includes python-sans-pip-wrapper
   ;; See /run/current-system/profile/share/guile/site/3.0/guix/build/pyproject-build-system.scm for more info.
   (arguments `(#:configure-flags '() ; passed to setuptools.build_meta.build_wheel(wheel_dir, config_settings=$(configure-flags))
                #:tests?          #f
                #:test-backend    'pytest
                #:test-flags      '())) ; passed to pytest -vv $(test-flags)
   (native-inputs (list
                   ;; Shell utilities
                   coreutils
                   ;; SSL/TLS
                   openssl
                   nss-certs
                   ;; Literate programming
                   emacs-no-x
                   emacs-htmlize
                   emacs-citeproc
                   git ; used by emacs
                   ;; Python3
                   python-wrapper
                   ;; Build/Test/Profile/Deploy utilities
                   python-setuptools
                   python-wheel
                   python-pypa-build
                   python-pytest
                   python-snakeviz
                   python-twine
                   python-pkginfo
                   ;; Notebook programming examples
                   python-matplotlib
                   python-dask
                   python-distributed))
   (propagated-inputs (list
                       ;; Runtime dependencies
                       python-numpy
                       python-scipy
                       python-rasterio-next
                       python-sortedcontainers
                       python-cython-3.0))
   (synopsis "A Python library for simulating fire behavior in a variety of ways.")
   (description "A Python library for simulating fire behavior in a variety of ways.")
   (home-page "https://github.com/pyregence/pyretechnics/")
   (license epl2.0)))

;; Return the package for guix commands that expect it
python-pyretechnics
