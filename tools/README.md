# Figuras de estructuras cristalinas para la web

`render_structure.py` genera las figuras `images/struct_*.png` de `publications.html` a partir de un CIF experimental.

## Entorno
Python ≥ 3.11 con `ase`, `numpy`, `scipy`, `matplotlib` y `pillow`. Por ejemplo:
```bash
conda create -n structviz -c conda-forge python=3.13 ase numpy scipy matplotlib pillow
conda activate structviz
```

## Uso
```bash
python tools/render_structure.py archivo.cif salida.png "Título" zeolite   # zeolitas
python tools/render_structure.py archivo.cif salida.png "Título" mof       # MOFs
python tools/render_structure.py archivo.cif salida.png "Título" mof 100   # forzar la vista [100]
```
Además del PNG escribe `salida_views.json` con la puntuación (diámetro libre proyectado, Å) de cada dirección [uvw] probada.
Para la web, las figuras se reducen a 640 px de lado.

## Qué hace
1. **Limpia el CIF**: conserva solo los bloques `data_` con coordenadas atómicas y elimina los campos de texto libre (formularios de checkCIF) que rompen el lector de ASE.
2. **Desorden**: conserva el grupo de desorden principal y una sola posición por sitio desordenado (la de mayor ocupación). En MOFs descarta además los sitios con ocupación < 0,5 (desorden orientacional sin grupos, p. ej. el agente director de los sod-ZMOF).
3. **Zeolitas**: solo la red (Si, O y H de silanoles). Se eliminan OSDA, F y agua. Los sitios mixtos Si/Ge se dibujan como Si.
4. **MOFs**: sin hidrógenos; se eliminan los fragmentos no unidos a la red (agua, contraiones, disolvente).
5. **Orientación**: elige la dirección de bajo índice cuya proyección muestra el canal más ancho y centra la imagen en él.

## Fuentes
`figures.csv` recoge, para cada figura, el CIF usado, su número CCDC y la vista. Las cinco primeras proceden de copias abiertas de los datos depositados (IZA-SC, COD o el CIF enviado a la CCDC). HPM-3 y ZEO-4A/4B están pendientes de descargar los CIF de la CCDC (Access Structures, descarga manual).

## Notas
- ASE guarda la fila del CIF de cada átomo en `atoms.arrays["spacegroup_kinds"]` (no en `get_tags()`), y los sitios mixtos como un solo átomo con `atoms.info["occupancy"]`.
- En HPM-16 (as-made) los –OH terminales de los sitios interrumpidos están desordenados en dos posiciones con ocupación 0,5; se dibuja una.
