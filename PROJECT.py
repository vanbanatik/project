def read_parameters(filename="parameters.txt"):

  start_data = {}

  try:
    with open(filename, "r", encoding="utf-8") as file:
      line_num = 0
      for line in file:
        line_num += 1
        clean_line = line.split("#")[0].strip()
        #Благодаря клинлайн можно будет пользователю комментарий оставить в txt файле
        if not clean_line:
            continue

        if "=" not in clean_line:
          raise ValueError(
              f"Ошибка в строке {line_num}: ожидается формат 'ключ = значение'."
          )
        key, value = clean_line.split("=", 1)
        start_data[key.strip().lower()] = value.strip()

  except FileNotFoundError as e:
    raise FileNotFoundError(
        f"Файл '{filename}' не найден. Создайте файл в папке перед запуском.") from e

  # Проверяем наличие всех обязательных ключей
  list_of_keys = ["profile_length", "num_layers", "depths", "velocities"]
  for key in list_of_keys:
    if key not in start_data:
      raise KeyError(f"Внутри файла '{filename}' отсутствует обязательный параметр: '{key}'.")

  # Преобразуем значения
  try:
    profile_length = float(start_data["profile_length"])
    num_layers = int(start_data["num_layers"])
    depths = [
        float(x.strip()) for x in start_data["depths"].split(",") if x.strip()
    ]
    velocities = [
        float(x.strip()) for x in start_data["velocities"].split(",") if x.strip()
    ]
  except ValueError as e:
    raise ValueError(
        f"Ошибка преобразования чисел в файле '{filename}': {e}"
    ) from e

  # Проверка ограничений задачи
  if profile_length <= 0:
    raise ValueError("Длина профиля (profile_length) должна быть больше 0.")

  if not (1 <= num_layers <= 3):
    raise ValueError("Количество слоёв (num_layers) должно быть от 1 до 3.")

  if len(depths) != num_layers:
    raise ValueError(
        f"Количество глубин ({len(depths)}) должно совпадатьс количеством"
        f" слоёв ({num_layers})."
    )

  if any(d <= 0 for d in depths):
    raise ValueError("глубины границ должны быть положительными.")

  if depths != sorted(depths) or len(set(depths)) != len(depths):
    raise ValueError(
        "Глубины границ должны возрастать (например: 100, 350)."
    )

  if len(velocities) != num_layers + 1:
    raise ValueError(
        f"Количество скоростей ({len(velocities)}) должно быть равно"
        f" num_layers + 1 ({num_layers + 1})."
    )

  if any(v <= 0 for v in velocities):
    raise ValueError("скорости должны быть положительными.")

  # Проверка условия существования головных волн
  for i in range(len(velocities) - 1):
    if velocities[i] >= velocities[i + 1]:
      print(f"Предупреждение: скорость V {i+1} ({velocities[i]}) >= V {i+2}"
          f" ({velocities[i+1]}). Головная волна на этой границе не образуется.")

  return {
      "profile_length": profile_length,
      "num_layers": num_layers,
      "depths": depths,
      "velocities": velocities,
  }


# Пример использования для дальнейших пунктов задачи
if __name__ == "__main__":
  try:
    params = read_parameters("parameters.txt")

    L = params["profile_length"]
    N = params["num_layers"]
    H = params["depths"]
    V = params["velocities"]

    print("Параметры успешно загружены:")
    print(f" Длина профиля: {L} м")
    print(f"  Количество слоёв: {N}")
    print(f"  Глубины границ: {H} м")
    print(f"  Скорости в слоях: {V} м/с")

  except Exception as error:
    print(f"Ошибка при чтении параметров: {error}")
