cmake_minimum_required(VERSION 3.10)

project(eigenvalues C)

add_executable(eigen
    main.c
    eigen.c
    matr.c
    print_matr.c
)
find_package(Threads REQUIRED)
target_link_libraries(eigen PRIVATE Threads::Threads)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
