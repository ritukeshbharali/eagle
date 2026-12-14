# Build the eagle documentation (HTML) with doxygen.
#
#   make        generate docs/html/index.html
#   make clean  remove the generated files

.PHONY: all clean

all:
	doxygen Doxyfile
	@if [ -s doxygen_warnings.log ]; then \
	  echo "doxygen warnings: see docs/doxygen_warnings.log"; \
	fi
	@echo "Open docs/html/index.html in a browser."

clean:
	rm -rf html doxygen_warnings.log
