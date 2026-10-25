; Oracle random numbers: read IDL's RANDOMN/RANDOMU draws from shared float32 streams
; ($PYCAL_RNG_NORMAL, $PYCAL_RNG_UNIFORM) so Python can replay exactly the same draws.
pro pycal_rng_open
  common pycal_rng, un, uu
  if n_elements(un) eq 0 then begin
    openr, un, getenv('PYCAL_RNG_NORMAL'), /get_lun
    openr, uu, getenv('PYCAL_RNG_UNIFORM'), /get_lun
  endif
end

function pycal_randomn, n
  common pycal_rng, un, uu
  pycal_rng_open
  if n_params() eq 0 then begin
    x = 0.0 & readu, un, x & return, x
  endif
  x = fltarr(n) & readu, un, x & return, x
end

function pycal_randomu, n
  common pycal_rng, un, uu
  pycal_rng_open
  x = fltarr(n) & readu, uu, x & return, x
end
