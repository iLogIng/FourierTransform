foreach(demo_name sine spectrum filter)
    add_executable(${demo_name} ${demo_name}.cpp)
    target_link_libraries(${demo_name} PRIVATE
        fourier
        pnmstream
        wavcore
    )
endforeach()
