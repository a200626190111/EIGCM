# RCSid $Id$

set(VERSION_FILE "${radiance_BINARY_DIR}/src/util/Version.c")
create_version_file("${VERSION_FILE}")
include(CheckCCompilerFlag)
set(COMMON_SRCS 
    threadpool.c
    tinycthread.c
    cmmap.c 
    cmconst.c 
    cmbsdf.c 
    cmatrix.c 
    cmatrixalign.c
    dctimestep.c 
)

if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64|AMD64|i[3-6]86|x86|X86)$")
    set(TARGET_IS_X86 TRUE)
else()
    set(TARGET_IS_X86 FALSE)
endif()

if(TARGET_IS_X86)
    if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
        check_c_compiler_flag("-mavx2" COMPILER_SUPPORTS_AVX2)
        check_c_compiler_flag("-mfma" COMPILER_SUPPORTS_FMA)
        
        if(COMPILER_SUPPORTS_AVX2 AND COMPILER_SUPPORTS_FMA)
            set(AVX2_SRCS mmavx2.c)
            set_source_files_properties(${AVX2_SRCS} PROPERTIES COMPILE_FLAGS "-mavx2 -mfma")
            set_source_files_properties(cmatrixalign.c PROPERTIES COMPILE_FLAGS "-mxsave")
            list(APPEND COMMON_SRCS ${AVX2_SRCS})
            add_compile_definitions(HAS_AVX2_COMPILED)
            message(STATUS "AVX2/FMA support enabled for mmavx2.c")
        endif()
    elseif(CMAKE_C_COMPILER_ID MATCHES "MSVC")
        check_c_compiler_flag("/arch:AVX2" COMPILER_SUPPORTS_AVX2)
        if(COMPILER_SUPPORTS_AVX2)
            set(AVX2_SRCS mmavx2.c)
            set_source_files_properties(${AVX2_SRCS} PROPERTIES COMPILE_FLAGS "/arch:AVX2")
            list(APPEND COMMON_SRCS ${AVX2_SRCS})
            add_compile_definitions(HAS_AVX2_COMPILED)
            message(STATUS "MSVC AVX2 support enabled for mmavx2.c")
        endif()
    endif()
else()
    message(STATUS "Non-x86 architecture detected (${CMAKE_SYSTEM_PROCESSOR}). Skipping AVX2 module.")
endif()

add_executable(dctimestep ${COMMON_SRCS})
target_link_libraries(dctimestep rtrad)

add_executable(findglare findglare.c glareval.c glaresrc.c setscan.c)
target_link_libraries(findglare rtrad)

add_executable(getinfo getinfo.c)
target_link_libraries(getinfo rtrad)

add_executable(glarendx glarendx.c)
target_link_libraries(glarendx rtrad)

add_executable(rad rad.c)
target_link_libraries(rad rtrad)

add_executable(rcrop rcrop.c)
target_link_libraries(rcrop rtrad)

if(WIN32)
  set(netproc_SOURCES win_netproc.c)
else()
  set(netproc_SOURCES netproc.c)
endif()

add_executable(ranimate ranimate.c ${netproc_SOURCES})
target_link_libraries(ranimate rtrad)

add_executable(rpiece rpiece.c "${VERSION_FILE}")
target_link_libraries(rpiece rtrad)

add_executable(vwrays vwrays.c)
target_link_libraries(vwrays rtrad)

add_executable(vwright vwright.c)
target_link_libraries(vwright rtrad)

add_executable(dcglare dcglare.c cmbsdf.c cmconst.c cmatrix.c cmglare.c)
target_link_libraries(dcglare rtrad)

add_executable(dcglare2 dcglare2.c cmbsdf.c cmconst.c cmatrix.c cmglare2.c)
target_link_libraries(dcglare2 rtrad)

find_package(Threads REQUIRED)
add_executable(specularcontrast
  specularcontrast.cpp
  specularcontrast_options.cpp)
target_compile_features(specularcontrast PRIVATE cxx_std_11)
if(WIN32)
  set(eigcm_data_sources ../rt/RdataShareWin.cpp)
else()
  set(eigcm_data_sources ../rt/RdataShareFile.cpp ../rt/RdataShareMap.cpp)
endif()
target_sources(specularcontrast PRIVATE specular_rcontrib_backend.cpp)
target_compile_definitions(specularcontrast PRIVATE SPECULARCONTRIB_BUILTIN_RCONTRIB=1)

if(NOT WIN32)
  add_custom_target(specularcontrast_regression
    COMMAND ${CMAKE_COMMAND} -E env
      OCONV=$<TARGET_FILE:oconv>
      bash ${CMAKE_CURRENT_SOURCE_DIR}/test_specularcontrast_regression.sh
      $<TARGET_FILE:specularcontrast>
    DEPENDS specularcontrast oconv
    VERBATIM)
endif()

add_executable(ttsuncontrast ttsuncontrast.cpp)
target_compile_features(ttsuncontrast PRIVATE cxx_std_11)
target_link_libraries(ttsuncontrast rtrad Threads::Threads)

add_executable(directlobecontrast
  directlobecontrast.cpp direct_lobe_backend.cpp direct_lobe_proposals.cpp)
target_compile_features(directlobecontrast PRIVATE cxx_std_11)
if(WIN32)
  target_sources(directlobecontrast PRIVATE direct_sun_windows.cpp)
  target_sources(specularcontrast PRIVATE specular_windows.cpp)
endif()
foreach(tool directlobecontrast specularcontrast)
  target_sources(${tool} PRIVATE
    ../rt/RcontribSimulManager.cpp
    ../rt/RtraceSimulManager.cpp
    ${eigcm_data_sources}
  )
  target_link_libraries(${tool} raycalls radiance cpprad rtrad Threads::Threads)
endforeach()
install(TARGETS directlobecontrast RUNTIME DESTINATION "bin")

#the next few libraries all need to include header files from the rt directory
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU" AND NOT MSVC)
  # Keep rt/version out of the standard <version> header search path.
  include_directories("$<$<COMPILE_LANGUAGE:C>:${CMAKE_CURRENT_SOURCE_DIR}/../rt>")
  foreach(tool directlobecontrast specularcontrast ttsuncontrast)
    target_compile_options(${tool} PRIVATE "-iquote${CMAKE_CURRENT_SOURCE_DIR}/../rt")
  endforeach()
else()
  include_directories("${CMAKE_CURRENT_SOURCE_DIR}/../rt")
endif()

add_executable(ranimove ranimove.c ranimove1.c ranimove2.c)
target_link_libraries(ranimove raycalls radiance rtrad)

add_executable(rsensor rsensor.c)
target_link_libraries(rsensor raycalls radiance rtrad)

add_executable(rttree_reduce rttree_reduce.c)
target_link_libraries(rttree_reduce rtrad)

add_executable(rcollate rcollate.c)
target_link_libraries(rcollate rtrad)

add_executable(rmtxop rmtxop.c rmatrix.c cmconst.c cmbsdf.c cmatrix.c rmconvert.c)
target_link_libraries(rmtxop rtrad)

add_executable(rcomb rcomb.c cmconst.c rmatrix.c)
target_link_libraries(rcomb rtrad)

add_executable(pvsum pvsum.c cmconst.c rmatrix.c)
target_link_libraries(pvsum rtrad)

add_executable(wrapBSDF wrapBSDF.c)
target_link_libraries(wrapBSDF rtrad)

add_executable(eplus_adduvf eplus_adduvf.c eplus_idf.c)
target_link_libraries(eplus_adduvf rtrad)

add_executable(rfluxmtx rfluxmtx.c)
target_link_libraries(rfluxmtx rtrad)

add_executable(evalglare evalglare.c pictool.c)
target_link_libraries(evalglare rtrad reetz)

add_executable(radcompare radcompare.c)
target_link_libraries(radcompare rtrad)

add_executable(rcode_depth rcode_depth.c)
target_link_libraries(rcode_depth rtrad)

add_executable(rcode_norm rcode_norm.c)
target_link_libraries(rcode_norm rtrad)

add_executable(rcode_ident rcode_ident.c)
target_link_libraries(rcode_ident rtrad)

if(X11_FOUND)
  add_executable(xglaresrc
    xglaresrc.c
    "${CMAKE_CURRENT_SOURCE_DIR}/../common/x11findwind.c"
  )
  target_link_libraries(xglaresrc rtrad ${X11_LIBRARIES})
  install(TARGETS xglaresrc
    RUNTIME DESTINATION "bin"
  )
endif()

#glrad needs to link against OpenGL libraries
if(APPLE)
  find_library(OPENGL_gl_LIBRARY
    NAMES GL MesaGL
    PATHS ${X11_LIB_SEARCH_PATH}
  )
  find_library(OPENGL_glu_LIBRARY
    NAMES GLU MesaGLU
    PATHS ${X11_LIB_SEARCH_PATH}
  )
  set(OPENGL_LIBRARIES ${OPENGL_gl_LIBRARY} ${OPENGL_glu_LIBRARY})
else()
  find_package(OpenGL REQUIRED)
  include_directories(${OPENGL_INCLUDE_DIR})
endif()

#check if we have SGIStereo.h
find_file(HAVE_SGISTEREO_H "SGIStereo.h" ${OPENGL_INCLUDE_DIR})
if(NOT HAVE_SGISTEREO_H)
  add_definitions(-DNOSTEREO)
endif()
if(UNIX AND X11_FOUND)
  add_executable(glrad glrad.c)
  target_link_libraries(glrad rgl rtrad ${OPENGL_LIBRARIES} ${X11_LIBRARIES})
  install(TARGETS glrad
    RUNTIME DESTINATION "bin"
  )
  if(CMAKE_SYSTEM_NAME STREQUAL "SunOS")
    target_link_libraries(glrad rt)
  endif()
endif()

if(UNIX)
  install(TARGETS rpiece
    RUNTIME DESTINATION "bin"
  )
endif()

install(TARGETS
  dcglare
  dcglare2
  dctimestep
  eplus_adduvf
  evalglare
  findglare
  getinfo
  glarendx
  rad
  radcompare
  ranimate
  ranimove
  rcode_depth
  rcode_ident
  rcode_norm
  rcollate
  rcrop
  rfluxmtx
  rmtxop
  rcomb
  rsensor
  specularcontrast
  ttsuncontrast
  rttree_reduce
  vwrays
  vwright
  wrapBSDF
  RUNTIME DESTINATION "bin"
)

file(COPY
  ambpos.cal
  disk2square.cal
  hsv_rgb.cal
  klems_full.cal
  klems_half.cal
  klems_quarter.cal
  minimalBSDFt.xml
  rambpos.cal
  reinhartb.cal
  tregsamp.dat
  WINDOW6BSDFt.xml
  DESTINATION "${CMAKE_BINARY_DIR}/lib"
)

if(WIN32)
   add_custom_target(bsdfview ALL
    COMMAND pp ${CMAKE_CURRENT_SOURCE_DIR}/bsdfview.pl -o ${CMAKE_CURRENT_SOURCE_DIR}/bsdfview.exe -d
  )
  add_custom_target(genBSDF ALL
    COMMAND pp ${CMAKE_CURRENT_SOURCE_DIR}/genBSDF.pl -o ${CMAKE_CURRENT_SOURCE_DIR}/genBSDF.exe -d
  )
  add_custom_target(genklemsamp ALL
    COMMAND pp ${CMAKE_CURRENT_SOURCE_DIR}/genklemsamp.pl -o ${CMAKE_CURRENT_SOURCE_DIR}/genklemsamp.exe -d
  )
  add_custom_target(genskyvec ALL
    COMMAND pp ${CMAKE_CURRENT_SOURCE_DIR}/genskyvec.pl -o ${CMAKE_CURRENT_SOURCE_DIR}/genskyvec.exe -d
  )
  add_custom_target(ltpict ALL
    COMMAND pp ${CMAKE_CURRENT_SOURCE_DIR}/ltpict.pl -o ${CMAKE_CURRENT_SOURCE_DIR}/ltpict.exe -d
  )
  add_custom_target(ltview ALL
    COMMAND pp ${CMAKE_CURRENT_SOURCE_DIR}/ltview.pl -o ${CMAKE_CURRENT_SOURCE_DIR}/ltview.exe -d
  )
  add_custom_target(objpict ALL
    COMMAND pp ${CMAKE_CURRENT_SOURCE_DIR}/objpict.pl -o ${CMAKE_CURRENT_SOURCE_DIR}/objpict.exe -d
  )
  add_custom_target(objview ALL
    COMMAND pp ${CMAKE_CURRENT_SOURCE_DIR}/objview.pl -o ${CMAKE_CURRENT_SOURCE_DIR}/objview.exe -d
  )
  add_custom_target(genambpos ALL
    COMMAND pp ${CMAKE_CURRENT_SOURCE_DIR}/genambpos.pl -o ${CMAKE_CURRENT_SOURCE_DIR}/genambpos.exe -d
  )
  add_custom_target(rcode2bmp ALL
    COMMAND pp ${CMAKE_CURRENT_SOURCE_DIR}/rcode2bmp.pl -o ${CMAKE_CURRENT_SOURCE_DIR}/rcode2bmp.exe -d
  )
  add_custom_target(rtpict ALL
    COMMAND pp ${CMAKE_CURRENT_SOURCE_DIR}/rtpict.pl -o ${CMAKE_CURRENT_SOURCE_DIR}/rtpict.exe -d
  )
  install(PROGRAMS
    bsdfview.exe
    genBSDF.exe
    genklemsamp.exe
    genskyvec.exe
    ltpict.exe
    ltview.exe
    objpict.exe
    objview.exe
    genambpos.exe
    rcode2bmp.exe
    rtpict.exe
    DESTINATION "bin"
  )
else()
  install_without_extension(
    bsdfview.pl
    compamb.csh
    dayfact.csh
    fieldcomb.csh
    genBSDF.pl
    genambpos.pl
    genklemsamp.pl
    genskyvec.pl
    glare.csh
    ltpict.pl
    ltview.pl
    objline.csh
    objpict.pl
    objview.pl
    raddepend.csh
    rcode2bmp.pl
    rlux.csh
    rtpict.pl
    vinfo.csh
  )
  # add_custom_target(trad ALL
  #   COMMAND csh -f ${CMAKE_CURRENT_SOURCE_DIR}/tradinstall.csh ../../build/bin ../../build/lib
  # )
  # install(FILES
  #   ${CMAKE_BINARY_DIR}/bin/trad
  #   DESTINATION "bin"
  #   PERMISSIONS OWNER_EXECUTE OWNER_WRITE OWNER_READ GROUP_EXECUTE GROUP_READ
  # )
endif()
