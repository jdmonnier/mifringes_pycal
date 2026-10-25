; Oracle random numbers: RANDOMU draws read from the shared float32 stream
; $PYCAL_RNG_UNIFORM, so Python can replay exactly the same draws.
function pycal_randomu, n
  common pycal_rng_u, uu
  if n_elements(uu) eq 0 then openr, uu, getenv('PYCAL_RNG_UNIFORM'), /get_lun
  x = fltarr(n) & readu, uu, x & return, x
end
