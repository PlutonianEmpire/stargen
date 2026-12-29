# Puts credits.txt together. The build runs this; see CMakeLists.txt.
#   cmake -DPARTS_DIR=<this folder> -DOUTPUT=<file to write> -P make_credits.cmake

file(WRITE "${OUTPUT}" "")
foreach(part people sources software history)
  file(READ "${PARTS_DIR}/${part}.txt" text)
  file(APPEND "${OUTPUT}" "${text}")
endforeach()
