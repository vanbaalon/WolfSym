# Separate library: never links or mutates the symbolic evaluation engine.
add_library(wolfsymb_math_layout SHARED line_breaker.cpp bridge.cpp)
target_compile_features(wolfsymb_math_layout PRIVATE cxx_std_17)
set_target_properties(wolfsymb_math_layout PROPERTIES PREFIX "" OUTPUT_NAME "_math_layout")
install(TARGETS wolfsymb_math_layout LIBRARY DESTINATION wolfsymb RUNTIME DESTINATION wolfsymb)
