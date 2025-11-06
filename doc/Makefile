all : doc

doc:
	pdflatex sph2cart_gto.tex && pdflatex sph2cart_gto.tex

clean:
	rm -f $(filter-out sph2cart_gto.tex, $(wildcard sph2cart_gto*))
