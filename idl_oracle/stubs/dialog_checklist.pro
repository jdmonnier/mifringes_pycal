; Oracle stand-in for Libraries/JDM_Misc/dialog_checklist.pro: no window; returns the
; dialog's default selection (the INITIAL indices) as a 0/1 array.
function dialog_checklist, list, initial=initial, _extra=ex
  sel = intarr(n_elements(list))
  if n_elements(initial) gt 0 then if initial[0] ge 0 then sel[initial] = 1
  return, sel
end
