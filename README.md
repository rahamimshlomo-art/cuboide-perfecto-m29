# Dos resultados auxiliares sobre el cuboide perfecto, fibra m = 29

**Shlomo Rahamim** (`@rahamimshlomo-art`) inició y dirige la investigación. Las derivaciones, la programación, el cómputo y la redacción se realizaron con **ChatGPT 6.2 Sol (Codex)**.

## Resultados

- Una cuártica explícita de género uno tiene puntos sobre los reales y todos los cuerpos p-ádicos, y carece de puntos racionales. El cálculo de Cassels descarta las cuatro clases que podría tener un punto racional. [Demostración](hasse-en-isogenia-mas-m29.tex) · [Datos y anclas locales del descenso](datos-descenso-m29.tex)
- Dos polinomios de división, de grados 420 y 841, son irreducibles sobre el campo auxiliar especificado en la prueba. El certificado usa dos reducciones finitas y comprueba que los cofactores enteros dividen las evaluaciones correspondientes. [Demostración](irreducibilidad-division-prima-m29.tex)

El problema del cuboide perfecto y el cierre de la fibra completa siguen abiertos. Estas dos notas documentan resultados demostrados en el curso de la investigación.

## Reproducción

Desde la raíz del repositorio, con Node.js 22 o posterior:

```sh
node certificar-irreducibilidad-division-m29.mjs
```

El auditor autocontenido de irreducibilidad usa `BigInt` para comprobar los recuentos de puntos, las potencias de Frobenius y las divisibilidades exactas. El apéndice de Hasse especifica los datos de la curva, el criterio nodal y las anclas locales. Las cuatro evaluaciones de Cassels dan signo negativo.
