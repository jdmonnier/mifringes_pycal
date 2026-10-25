; Oracle random numbers: RANDOMN draws read from the shared float32 stream
; $PYCAL_RNG_NORMAL, so Python can replay exactly the same draws.
function pycal_randomn, n
  common pycal_rng_n, un
  if n_elements(un) eq 0 then openr, un, getenv('PYCAL_RNG_NORMAL'), /get_lun
  if n_params() eq 0 then begin
    x = 0.0 & readu, un, x & return, x
  endif
  x = fltarr(n) & readu, un, x & return, x
end
