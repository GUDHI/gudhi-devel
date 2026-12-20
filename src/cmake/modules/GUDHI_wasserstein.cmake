# MSVC relies on /fp:strict. Other compilers use local barriers in the header.
function(gudhi_wasserstein_rounding target)
  if(MSVC)
    target_compile_options(${target} PRIVATE /fp:strict)
  endif()
endfunction()
