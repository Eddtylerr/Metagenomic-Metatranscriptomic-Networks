---
name: ags-network-style
description: Visualiza redes microbianas GEXF con el estilo de Acosta para el manuscrito AGS. Úsala para figuras de influente y efluente, comparar SparCC y multi-SPIEC-EASI o preparar redes para Gephi conservando coordenadas, taxonomía y marcas MAG. También sirve para otros estudios cuando el usuario pide este estilo. No infiere redes.
---

# Redes de Acosta

Conserva la topología científica y trabaja sobre copias. Para el manuscrito usa rótulos en inglés, Arial, fondo blanco e influente a la izquierda. Responde en el idioma del usuario.

## Elección de plantilla

- Para las redes de septiembre del estudio AGS y sus subconjuntos, usa `--ags`. El archivo `assets/ags.tsv` contiene las posiciones de Gephi, los colores y las coincidencias de género con MAG por condición de las Figuras 2 y 3. La clave es condición más feature_id. Mantén la misma escala espacial entre métodos para cada condición. Los dos paneles tienen distribuciones independientes.
- Para otro estudio, omite `--ags`. Usa las coordenadas viz:position de su propio GEXF y solo los MAG documentados mediante mag_match. Si faltan posiciones, busca un GEXF o SVG de referencia y valida la correspondencia por ID. Para redes nuevas sin referencia, el ajuste histórico de Gephi es Fruchterman–Reingold, área 10000, gravedad 10, velocidad 1. Si se usa otra implementación, indica cuál. Guarda una referencia por condición antes de comparar subconjuntos. No asignes coordenadas por orden de filas ni reutilices coincidencias de otro estudio.
- La fuente habitual de este proyecto es data/gephi/. Las variantes son Joint_SparCC, DNA_SparCC, RNA_SparCC y Multi_SPIEC_EASI_MB_StARS. Para estas últimas indica que StARS no discriminó penalizaciones con tres observaciones y que el ajuste es exploratorio. No extrapoles esa limitación a otros estudios.

## Generación

Usa Python 3 con networkx, matplotlib, numpy y Arial instalada. Si falta Arial, indica que se usó DejaVu Sans. Resuelve la ruta de scripts/render.py desde esta skill y las entradas desde el proyecto. Elige un destino nuevo por comparación.

```bash
python3 "$SKILL_DIR/scripts/render.py" Influent_DNA_SparCC.gexf Effluent_DNA_SparCC.gexf --ags --panels Influent Effluent --title "SparCC   /   DNA only" --out figures/DNA
```

Acepta uno o dos GEXF estáticos, simples y no dirigidos con signo explícito en sign. Para IDs numéricos de Gephi, prepara una copia con feature_id verificado. Fuera de la plantilla se requiere node_class (bacteria, archaea, virus, marker_DNA, marker_RNA) y se admite phylum o lineage. No deduzcas el signo de un peso absoluto. Usa --note para una nota breve y --top para ajustar las etiquetas por clase.

## Convenciones y control

- Círculos para bacterias y arqueas, rombos negros para virus, hexágonos azules para ADN y pentágonos naranjas para ARN. El borde magenta indica una coincidencia de género con un MAG de la misma condición. Verde azulado indica asociación positiva y verde lima negativa.
- Recalcula la intermediación no ponderada en cada grafo para la escala visual y las tres etiquetas principales por clase. El tamaño es relativo a cada panel. No interpretes la distancia visual como fuerza estadística ni el tamaño como evidencia de una función clave.
- El script comprueba la conservación de nodos, aristas y atributos de entrada. Revisa nodes.tsv, etiquetas, leyendas y márgenes de los paneles. Verifica que las coordenadas de los nodos compartidos coincidan entre métodos de una misma condición.
- Entrega copias GEXF posicionadas y, si se piden figuras, PDF, SVG editable y PNG de 300 ppp. Las formas, los bordes MAG y la rotulación editorial se reproducen en las figuras. Gephi puede mostrar directamente las posiciones, tamaños y colores con otra apariencia. Identifica el programa usado para renderizar. No edites el manuscrito salvo que se solicite.
