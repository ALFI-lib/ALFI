#pragma once

#include <algorithm>
#include <cmath>
#include <iostream>
#include <utility>

#include "../config.h"
#include "../util/misc.h"

namespace alfi::smooth {
	template <typename Number = DefaultNumber, template <typename, typename...> class Container = DefaultContainer>
	class ExponentialMovingAverage {
	public:
		enum class Type {
			LEFT,
			CENTER_LEFT,
			CENTER = CENTER_LEFT,
			CENTER_RIGHT,
			RIGHT,

			Default = RIGHT
		};

		static Container<Number> compute_values(
				const Container<Number>& X,
				const Container<Number>& Y,
				SizeT length,
				Number alpha,
				Type type = Type::Default
		) {
			if (X.size() != Y.size()) {
				std::cerr << "Error in function " << __FUNCTION__
						  << ": Vectors X (of size " << X.size()
						  << ") and Y (of size " << Y.size()
						  << ") are not the same size. Returning an empty array..." << std::endl;
				return {};
			}

			if (length == 0) {
				std::cerr << "Error in function " << __FUNCTION__
						  << ": length is zero. Returning an empty array..." << std::endl;
				return {};
			}

			if (alpha < 0 || alpha > 1) {
				std::cerr << "Error in function " << __FUNCTION__
						  << ": alpha must be in [0, 1]. Returning an empty array..." << std::endl;
				return {};
			}

			const SizeT n = Y.size();

			if (length > n) {
				return {};
			}

			Container<Number> values;
			values.resize(n - length + 1);

			SizeT left = 0;
			SizeT right = 0;

			switch (type) {
				case Type::LEFT:
					right = length - 1;
					break;
				case Type::CENTER_LEFT:
					left = (length - 1) / 2;
					right = length - 1 - left;
					break;
				case Type::CENTER_RIGHT:
					left = length / 2;
					right = length - 1 - left;
					break;
				case Type::RIGHT:
					left = length - 1;
					break;
			}

			const SizeT first = left;
			const SizeT last = n - right - 1;

			Number sum = 0;

			for (SizeT j = 0; j < length; ++j) {
				sum += Y[j];
			}

			Number ema = sum / length;
			values[0] = ema;

			for (SizeT i = first + 1; i <= last; ++i) {
				ema = alpha * Y[i+right] + (1 - alpha) * ema;
				values[i-first] = ema;
			}

			return values;
		}

		ExponentialMovingAverage() = default;

		template <typename ContainerXType>
		ExponentialMovingAverage(
				ContainerXType&& X,
				const Container<Number>& Y,
				SizeT length,
				Number alpha = Number(-1),
				Type type = Type::Default
		) {
			construct(std::forward<ContainerXType>(X), Y, length, alpha, type);
		}

		ExponentialMovingAverage(const ExponentialMovingAverage& other) = default;
		ExponentialMovingAverage(ExponentialMovingAverage&& other) noexcept = default;

		ExponentialMovingAverage& operator=(const ExponentialMovingAverage& other) = default;
		ExponentialMovingAverage& operator=(ExponentialMovingAverage&& other) noexcept = default;

		template <typename ContainerXType>
		void construct(
				ContainerXType&& X,
				const Container<Number>& Y,
				SizeT length,
				Number alpha = Number(-1),
				Type type = Type::Default
		) {
			if (X.size() != Y.size()) {
				std::cerr << "Error in function " << __FUNCTION__
						  << ": Vectors X (of size " << X.size()
						  << ") and Y (of size " << Y.size()
						  << ") are not the same size. Doing nothing..." << std::endl;
				return;
			}

			if (X.empty()) {
				std::cerr << "Error in function " << __FUNCTION__
						  << ": input data is empty. Doing nothing..." << std::endl;
				return;
			}

			if (length == 0) {
				std::cerr << "Error in function " << __FUNCTION__
						  << ": length is zero. Doing nothing..." << std::endl;
				return;
			}

			if (alpha < 0 || alpha > 1) {
				std::cerr << "Error in function " << __FUNCTION__
						  << ": alpha must be in [0, 1]. Doing nothing..." << std::endl;
				return;
			}

			auto values = compute_values(X, Y, length, alpha, type);

			if (values.empty()) {
				std::cerr << "Error in function " << __FUNCTION__
						  << ": failed to compute values. Not changing the object..." << std::endl;
				return;
			}

			SizeT left = 0;
			SizeT right = 0;

			switch (type) {
				case Type::LEFT:
					right = length - 1;
					break;
				case Type::CENTER_LEFT:
					left = (length - 1) / 2;
					right = length - 1 - left;
					break;
				case Type::CENTER_RIGHT:
					left = length / 2;
					right = length - 1 - left;
					break;
				case Type::RIGHT:
					left = length - 1;
					break;
			}

			_type = type;
			_alpha = alpha;
			_length = length;
			_X = std::forward<ContainerXType>(X);
			_values = std::move(values);
			_first = left;
			_last = Y.size() - right - 1;
		}

		Number eval(const Number& x) const {
			return eval(x, std::distance(
				_X.begin(),
				util::misc::first_leq_or_begin(_X.begin(), _X.end(), x)
			));
		}

		Number eval(const Number& x, SizeT segment) const {
			if (_values.empty()) {
				return NAN;
			}
			if (x < _X[_first] || x > _X[_last]) {
				return NAN;
			}
			if (_first == _last) {
				return x == _X[_first] ? _values[0] : NAN;
			}

			segment = std::clamp(segment, _first, _last - 1);
			const auto values_segment = segment - _first;

			const Number t = (x - _X[segment]) / (_X[segment+1] - _X[segment]);

			return _values[values_segment] + t * (_values[values_segment+1] - _values[values_segment]);
		}

		Container<Number> eval(const Container<Number>& xx, bool sorted = true) const {
			Container<Number> result(xx.size());

			if (sorted) {
				for (SizeT i = 0, i_x = _first; i < xx.size(); ++i) {
					while (i_x < _last && xx[i] >= _X[i_x+1])
						++i_x;
					result[i] = eval(xx[i], i_x);
				}
			} else {
				for (SizeT i = 0; i < xx.size(); ++i) {
					result[i] = eval(xx[i]);
				}
			}

			return result;
		}

		Number operator()(const Number& x) const {
			return eval(x);
		}

		Container<Number> operator()(const Container<Number>& xx) const {
			return eval(xx);
		}

		Type type() const {
			return _type;
		}

		Number alpha() const {
			return _alpha;
		}

		SizeT length() const {
			return _length;
		}

		const Container<Number>& X() const & {
			return _X;
		}

		Container<Number>&& X() && {
			return std::move(_X);
		}

		const Container<Number>& values() const & {
			return _values;
		}

		Container<Number>&& values() && {
			return std::move(_values);
		}

		SizeT first() const {
			return _first;
		}

		SizeT last() const {
			return _last;
		}

	private:
		Type _type = Type::Default;
		Number _alpha = 0;
		SizeT _length = 0;
		Container<Number> _X = {};
		Container<Number> _values = {};
		SizeT _first = 0;
		SizeT _last = 0;
	};
}