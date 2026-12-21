SUBDIRS := functions tests performances

# Compilation parallèle par défaut ; « make JOBS= » pour la désactiver.
JOBS ?= -j

.PHONY: all install clean

all: install

# L'ordre compte : functions/ fournit la bibliothèque aux deux autres dossiers.
install:
	@for dir in $(SUBDIRS); do \
		$(MAKE) $(JOBS) -C $$dir || exit 1; \
	done

clean:
	rm -f *.o *~ *.so LinearAlgebraBasics.h
	@for dir in $(SUBDIRS); do \
		$(MAKE) -C $$dir clean || exit 1; \
	done
